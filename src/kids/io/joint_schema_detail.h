#pragma once
#include <kids/data/model_params.h>
#include <set>
#include <numbers>
#include <yaml-cpp/yaml.h>

namespace kids::io::detail {
inline std::vector<reduce::JointCalibration>
read_joint_models(const YAML::Node &node) {
  using namespace reduce;
  if (!node.IsMap() || node.size() != 2 || !node["schema"] ||
      node["schema"].as<std::string>() != "kids.joint/1" ||
      !node["groups"].IsSequence())
    throw Error(ErrorCode::model_params, "invalid joint calibration schema");
  auto vector = [](const YAML::Node &v) {
    if (!v.IsSequence())
      throw Error(ErrorCode::model_params, "joint vector must be a sequence");
    Eigen::VectorXd out(v.size());
    for (std::size_t i = 0; i < v.size(); ++i)
      out(i) = v[i].as<double>();
    return out;
  };
  auto matrix = [](const YAML::Node &v, std::size_t rows, std::size_t cols) {
    if (!v.IsSequence() || v.size() != rows)
      throw Error(ErrorCode::model_params, "joint matrix row count differs");
    Matrix out(rows, cols);
    for (std::size_t r = 0; r < rows; ++r) {
      if (!v[r].IsSequence() || v[r].size() != cols)
        throw Error(ErrorCode::model_params,
                    "joint matrix column count differs");
      for (std::size_t c = 0; c < cols; ++c)
        out(r, c) = v[r][c].as<double>();
    }
    return out;
  };
  std::vector<JointCalibration> out;
  for (const auto &g : node["groups"]) {
    const std::set<std::string> names{
        "group_id",     "gain_family", "channels",    "resonator_ids",
        "probes",       "fr",          "r",           "gain_model",
        "a_nl", "nonlinear_branch",      "coupling_re", "coupling_im", "iq_covariance",
        "noise_source", "fit_flag",    "rank_rtol",   "condition_max"};
    if (!g.IsMap() || g.size() != names.size())
      throw Error(ErrorCode::model_params, "invalid joint calibration fields");
    for (const auto &entry : g)
      if (!names.contains(entry.first.as<std::string>()))
        throw Error(ErrorCode::model_params, "unknown joint calibration field");
    JointCalibration cal;
    cal.group_id = g["group_id"].as<std::string>();
    cal.gain_family = g["gain_family"].as<std::string>();
    cal.channels = g["channels"].as<std::vector<Index>>();
    cal.resonator_ids = g["resonator_ids"].as<std::vector<std::string>>();
    auto m = cal.channels.size(), n = cal.resonator_ids.size();
    cal.model.probes = vector(g["probes"]);
    cal.model.fr = vector(g["fr"]);
    cal.model.r = vector(g["r"]);
    if (m == 0 || n == 0 || cal.model.probes.size()!=m || cal.model.fr.size()!=n || cal.model.r.size()!=n)
      throw Error(ErrorCode::model_params,"invalid joint model axes");
    const auto gain = g["gain_model"];
    const std::set<std::string> gain_names = cal.gain_family == "affine"
      ? std::set<std::string>{"f_g","H0_re","H0_im","H1_re","H1_im"}
      : std::set<std::string>{"f_g","H0_re","H0_im","gain_a","tau"};
    if (!gain.IsMap() || gain.size()!=gain_names.size())
      throw Error(ErrorCode::model_params,"invalid gain fields");
    for (const auto &entry:gain)
      if (!gain_names.contains(entry.first.as<std::string>()))
        throw Error(ErrorCode::model_params,"unknown gain field");
    const auto fg = vector(gain["f_g"]);
    auto re = vector(gain["H0_re"]), im = vector(gain["H0_im"]);
    if (fg.size()!=m || re.size()!=m || im.size()!=m || !fg.allFinite() || !re.allFinite() || !im.allFinite())
      throw Error(ErrorCode::model_params,"invalid joint gain model");
    cal.model.gain = re.cast<std::complex<double>>() + std::complex<double>(0,1)*im;
    if (cal.gain_family == "affine") {
      re=vector(gain["H1_re"]); im=vector(gain["H1_im"]);
      if (re.size()!=m || im.size()!=m || !re.allFinite() || !im.allFinite()) throw Error(ErrorCode::model_params,"invalid gain slope axes");
      for (std::size_t k=0;k<m;++k)
        cal.model.gain(k)+=std::complex<double>(re(k),im(k))*(cal.model.probes(k)-fg(k));
    } else if (cal.gain_family == "delay") {
      re=vector(gain["gain_a"]); im=vector(gain["tau"]);
      if (re.size()!=m || im.size()!=m || !re.allFinite() || !im.allFinite()) throw Error(ErrorCode::model_params,"invalid gain delay axes");
      for (std::size_t k=0;k<m;++k)
        cal.model.gain(k)*=std::exp(std::complex<double>(re(k),-2*std::numbers::pi*im(k))*(cal.model.probes(k)-fg(k)));
    } else throw Error(ErrorCode::model_params,"invalid gain family");
    const auto strength=vector(g["a_nl"]);
    if (strength.size()!=n || cal.model.r.size()!=n || !strength.allFinite() || (strength.array()<0).any())
      throw Error(ErrorCode::model_params,"invalid nonlinear strength");
    cal.model.b=(2*strength.array()*cal.model.r.array().cube()).matrix();
    cal.model.nonlinear_branch=g["nonlinear_branch"].as<std::string>();
    cal.report_model=YAML::Dump(g);
    cal.model.coupling =
        matrix(g["coupling_re"], m, n).cast<std::complex<double>>() +
        std::complex<double>(0, 1) * matrix(g["coupling_im"], m, n);
    cal.model.iq_covariance = matrix(g["iq_covariance"], 2 * m, 2 * m);
    cal.noise_source = g["noise_source"].as<std::string>();
    cal.fit_flag = g["fit_flag"].as<std::uint32_t>();
    cal.rank_rtol = g["rank_rtol"].as<double>();
    if (!g["condition_max"].IsNull())
      cal.condition_max = g["condition_max"].as<double>();
    out.push_back(std::move(cal));
  }
  return out;
}
} // namespace kids::io::detail
