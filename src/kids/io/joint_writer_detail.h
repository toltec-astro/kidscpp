#pragma once
#include <kids/model/flags.h>
#include <kids/reduce/timestream.h>
#include <netcdf.h>
#include <optional>

namespace kids::io::detail {
using namespace reduce;
std::string joint_group_metadata(std::span<const JointTimeStreamResult> groups);
template <class Writer>
void append_joint(Writer &file, int sample_dimension, Index start,
                  std::span<const reduce::JointTimeStreamResult> groups) {
  if (groups.empty()) {
    if (file.has_variable("joint_r"))
      throw Error(ErrorCode::shape, "joint groups disappeared between chunks");
    return;
  }
  Index nr = 0, na = 0, samples = groups.front().r.rows();
  for (const auto &g : groups) {
    auto n = static_cast<Index>(g.calibration.resonator_ids.size());
    auto a = static_cast<Index>(g.calibration.channels.size()) * n;
    if (start < 0 || g.r.rows() != samples || g.fr.rows() != samples ||
        g.x.rows() != samples || g.r.cols() != n || g.fr.cols() != n ||
        g.x.cols() != a || g.flags.size() != samples ||
        g.residual_norm.size() != samples || g.sample_rank.size() != samples ||
        g.sample_condition.size() != samples)
      throw Error(ErrorCode::shape, "joint output dimensions disagree");
    nr += n;
    na += a;
  }
  auto metadata = joint_group_metadata(groups);
  const auto ng = static_cast<Index>(groups.size());
  file.begin();
  auto dim = [&](const char *name, Index size) {
    return file.dimension(name, size);
  };
  auto var = [&](const char *name, nc_type type,
                 std::initializer_list<int> dims) {
    return file.variable(name, type, dims);
  };
  auto text = [&](int var, const char *name, const std::string &value) {
    file.text(var, name, value);
  };
  const int rd = dim("joint_resonator", nr), ad = dim("joint_association", na),
            gd = dim("joint_group", ng);
  if (auto old = file.attribute("joint_groups"); old && *old != metadata)
    throw Error(ErrorCode::model_params,
                "joint calibration changed between chunks");
  text(NC_GLOBAL, "joint_groups", metadata);
  text(NC_GLOBAL, "joint_schema", "kids.joint_solved/1");
  int r = var("joint_r", NC_DOUBLE, {sample_dimension, rd}),
      fr = var("joint_fr", NC_DOUBLE, {sample_dimension, rd});
  int x = var("joint_x", NC_DOUBLE, {sample_dimension, ad}),
      flags = var("joint_flags", NC_USHORT, {sample_dimension, gd});
  int norm = var("joint_residual_norm", NC_DOUBLE, {sample_dimension, gd});
  int sr = var("joint_sample_rank", NC_INT, {sample_dimension, gd});
  int sc = var("joint_sample_condition", NC_DOUBLE, {sample_dimension, gd});
  int rank = var("joint_rank", NC_INT, {gd}),
      condition = var("joint_condition", NC_DOUBLE, {gd});
  int fit = var("joint_fit_flag", NC_DOUBLE, {gd}),
      quality = var("joint_calibration_flags", NC_BYTE, {gd});
  int ac = var("joint_association_channel", NC_INT, {ad}),
      ar = var("joint_association_resonator", NC_INT, {ad});
  text(r, "units", "1");
  text(fr, "units", "Hz");
  text(x, "units", "1");
  text(x, "definition", "probe[channel] / joint_fr[resonator] - 1");
  text(norm, "definition", "Euclidean norm of covariance-whitened IQ residual");
  for (int v : {flags, quality}) {
    text(v, "flag_meanings",
         "nonfinite_input singular_response nonfinite_output invalid_model "
         "recovery_failed condition_high residual_high ambiguous_solution outside_domain iteration_limit stalled unstable_response");
    const std::vector<double> masks{1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048};
    file.numbers(v, "flag_masks", masks);
  }
  std::string meanings;
  std::vector<double> masks;
  for (const auto &[name, mask] : fit_flag_definitions) {
    if (!meanings.empty())
      meanings += " ";
    meanings += name;
    masks.push_back(mask);
  }
  text(fit, "flag_meanings", meanings);
  file.numbers(fit, "flag_masks", masks);
  file.end();
  Index ro = 0, ao = 0;
  for (Index k = 0; k < ng; ++k) {
    const auto &g = groups[k];
    auto n = g.r.cols(), a = g.x.cols();
    auto put = [&](int id, const Matrix &values, Index column) {
      const std::size_t offset[]{static_cast<std::size_t>(start),
                                 static_cast<std::size_t>(column)};
      const std::size_t count[]{static_cast<std::size_t>(samples),
                                static_cast<std::size_t>(values.cols())};
      file.put(id, {offset, offset + 2}, {count, count + 2}, values.data());
    };
    put(r, g.r, ro);
    put(fr, g.fr, ro);
    put(x, g.x, ao);
    put(norm, g.residual_norm, k);
    put(sc, g.sample_condition, k);
    const std::size_t offset[]{static_cast<std::size_t>(start),
                               static_cast<std::size_t>(k)};
    const std::size_t count[]{static_cast<std::size_t>(samples), 1};
    Eigen::VectorXd flag_values = g.flags.cast<double>();
    file.put(flags, {offset, offset + 2}, {count, count + 2},
             flag_values.data());
    Eigen::VectorXd ranks = g.sample_rank.cast<double>();
    file.put(sr, {offset, offset + 2}, {count, count + 2}, ranks.data());
    const std::size_t ki = k;
    const double rank_value = g.rank, calibration_flags = g.calibration_flags;
    const double fit_value = g.calibration.fit_flag;
    file.put(rank, {ki}, {1}, &rank_value);
    file.put(condition, {ki}, {1}, &g.condition);
    file.put(fit, {ki}, {1}, &fit_value);
    file.put(quality, {ki}, {1}, &calibration_flags);
    std::vector<double> channels(a), resonators(a);
    for (Index c = 0; c < static_cast<Index>(g.calibration.channels.size());
         ++c)
      for (Index j = 0; j < n; ++j) {
        channels[c * n + j] = g.calibration.channels[c];
        resonators[c * n + j] = ro + j;
      }
    const std::size_t pos = ao, length = a;
    file.put(ac, {pos}, {length}, channels.data());
    file.put(ar, {pos}, {length}, resonators.data());
    ro += n;
    ao += a;
  }
}

} // namespace kids::io::detail
