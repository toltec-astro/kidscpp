// Real-data experiment driver; the numerical implementation is
// kids/model/joint.h.
#include <fstream>
#include <iostream>
#include <kids/model/joint.h>
#include <yaml-cpp/yaml.h>
using namespace kids::reduce;
Eigen::VectorXd vector(const YAML::Node &n) {
  Eigen::VectorXd x(n.size());
  for (std::size_t i = 0; i < n.size(); ++i)
    x(i) = n[i].as<double>();
  return x;
}
Matrix matrix(const YAML::Node &n) {
  Matrix x(n.size(), n[0].size());
  for (std::size_t i = 0; i < n.size(); ++i)
    for (std::size_t j = 0; j < n[i].size(); ++j)
      x(i, j) = n[i][j].as<double>();
  return x;
}
YAML::Node node(const Matrix &x) {
  YAML::Node a;
  for (Eigen::Index i = 0; i < x.rows(); ++i) {
    YAML::Node r;
    for (Eigen::Index j = 0; j < x.cols(); ++j)
      r.push_back(x(i, j));
    a.push_back(r);
  }
  return a;
}
int main(int argc, char **argv) {
  if (argc != 3)
    return 2;
  try {
    auto doc = YAML::LoadFile(argv[1]);
    JointModel m;
    m.probes = vector(doc["probes"]);
    m.fr = vector(doc["fr"]);
    m.r = vector(doc["r"]);
    m.gain = vector(doc["gain_re"]).cast<std::complex<double>>() +
             std::complex<double>(0, 1) * vector(doc["gain_im"]);
    m.coupling = matrix(doc["c_re"]).cast<std::complex<double>>() +
                 std::complex<double>(0, 1) * matrix(doc["c_im"]);
    m.iq_covariance = matrix(doc["iq_covariance"]);
    JointTimeStreamSolver solver(m, 1e-8,
                                 doc["condition_max"]
                                     ? doc["condition_max"].as<double>()
                                     : std::numeric_limits<double>::infinity());
    YAML::Node output;
    output["rank"] = solver.rank();
    output["condition"] = solver.condition();
    output["flag"] = int(solver.flags());
    output["covariance"] = node(solver.covariance());
    output["noise_amplification"] = node(solver.noise_amplification());
    output["jacobian"] = node(solver.response_jacobian());
    for (const auto &entry : doc["signals"]) {
      auto key = entry.first.as<std::string>();
      auto r =
          solver.solve(matrix(entry.second["I"]), matrix(entry.second["Q"]));
      output[key]["fr"] = node(r.fr);
      output[key]["r"] = node(r.r);
      for (Eigen::Index i = 0; i < r.flags.size(); ++i) {
        output[key]["flags"].push_back(int(r.flags(i)));
        output[key]["residual_norm"].push_back(r.residual_norm(i));
      }
    }
    YAML::Emitter emitter;
    emitter.SetDoublePrecision(17);
    emitter << output;
    std::ofstream(argv[2]) << emitter.c_str();
  } catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
  }
}
