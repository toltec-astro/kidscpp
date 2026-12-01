#include <kids/model/flags.h>
#include <kids/model/joint.h>
#include <set>

namespace kids::reduce {
std::vector<JointTimeStreamResult>
solve_joint_timestream(Samples i, Samples q, const TimeStreamSolver &prepared,
                       double normalization,
                       std::map<std::string, JointSolveCheckpoint> *checkpoints,
                       const std::vector<bool> &reset, double state_step_max,
                       std::span<const std::string> requested_groups) {
  const auto &table = prepared.model_params();
  if (i.cols() != prepared.channels() || q.rows() != i.rows() ||
      q.cols() != i.cols())
    throw Error(ErrorCode::shape,
                "joint input axes differ from prepared channels");
  std::set<std::string> requested(requested_groups.begin(), requested_groups.end());
  if (requested.size()!=requested_groups.size())
    throw Error(ErrorCode::selection, "Duplicate requested joint group");
  for (const auto &id: requested)
    if (std::none_of(table.joint_models.begin(), table.joint_models.end(),
                    [&](const auto &g) { return g.group_id==id; }))
      throw Error(ErrorCode::selection, "Requested joint group absent from calibration");
  std::vector<JointTimeStreamResult> result;
  std::set<std::string> group_ids;
  std::set<Index> assigned;
  for (const auto &source : table.joint_models) {
    const auto m = source.channels.size(), n = source.resonator_ids.size();
    if (source.group_id.empty() || !group_ids.insert(source.group_id).second ||
        !m || !n || source.model.probes.size() != static_cast<Index>(m) ||
        source.model.fr.size() != static_cast<Index>(n) ||
        source.noise_source.empty() ||
        (source.gain_family != "affine" && source.gain_family != "delay") ||
        std::set<std::string>(source.resonator_ids.begin(),
                              source.resonator_ids.end())
                .size() != n ||
        std::any_of(source.resonator_ids.begin(), source.resonator_ids.end(),
                    [](const auto &s) { return s.empty(); }))
      throw Error(ErrorCode::model_params, "invalid joint identities");
    // Validate the complete payload even when only a subset is requested.
    JointTimeStreamSolver complete(source.model, source.rank_rtol,
                                   source.condition_max);
    std::vector<Index> positions, original;
    for (std::size_t k = 0; k < m; ++k) {
      if (source.channels[k] < 0 || !assigned.insert(source.channels[k]).second)
        throw Error(ErrorCode::model_params,
                    "joint groups reuse a channel identity");
      auto found = std::find(table.channels.begin(), table.channels.end(),
                             source.channels[k]);
      if (found == table.channels.end())
        continue;
      auto position = std::distance(table.channels.begin(), found);
      if (table.f_in_hz(position) != source.model.probes(k))
        throw Error(ErrorCode::frequency,
                    "joint probe differs from acquired calibration probe");
      positions.push_back(position);
      original.push_back(k);
    }
    if (!requested.empty() && !requested.contains(source.group_id)) continue;
    if (positions.empty())
      continue;
    JointTimeStreamResult out;
    out.calibration = source;
    out.state_step_max = state_step_max;
    auto &cal = out.calibration;
    auto &model = cal.model;
    const auto selected = positions.size();
    cal.channels.clear();
    model.probes.resize(selected);
    model.gain.resize(selected);
    model.coupling.resize(selected, n);
    model.iq_covariance.resize(2 * selected, 2 * selected);
    Matrix real(i.rows(), selected), imag(q.rows(), selected);
    for (std::size_t k = 0; k < selected; ++k) {
      auto p = original[k];
      cal.channels.push_back(source.channels[p]);
      model.probes(k) = source.model.probes(p);
      model.gain(k) = source.model.gain(p);
      model.coupling.row(k) = source.model.coupling.row(p);
      real.col(k) = i.col(positions[k]);
      imag.col(k) = q.col(positions[k]);
      for (std::size_t l = 0; l < selected; ++l)
        for (int a = 0; a < 2; ++a)
          for (int b = 0; b < 2; ++b)
            model.iq_covariance(k + a * selected, l + b * selected) =
                source.model.iq_covariance(p + a * m, original[l] + b * m);
    }
    JointTimeStreamSolver solver(model, cal.rank_rtol, cal.condition_max, true, state_step_max);
    auto solved = solver.solve(real, imag, normalization,
        checkpoints ? &(*checkpoints)[cal.group_id] : nullptr, reset);
    out.r = std::move(solved.r);
    out.fr = std::move(solved.fr);
    out.flags = std::move(solved.flags);
    out.residual_norm = std::move(solved.residual_norm);
    out.sample_rank = std::move(solved.rank);
    out.sample_condition = std::move(solved.condition);
    out.rank = solver.rank();
    out.condition = solver.condition();
    out.singular_values = solver.singular_values();
    out.covariance = solver.covariance();
    out.noise_amplification = solver.noise_amplification();
    out.calibration_flags = solver.flags();
    if (cal.fit_flag & fit_unusable) {
      if (checkpoints) checkpoints->erase(cal.group_id);
      out.calibration_flags |= invalid_model;
      for (Index s = 0; s < out.flags.size(); ++s)
        out.flags(s) |= invalid_model;
      out.r.setConstant(std::numeric_limits<double>::quiet_NaN());
      out.fr.setConstant(std::numeric_limits<double>::quiet_NaN());
      out.residual_norm.setConstant(std::numeric_limits<double>::quiet_NaN());
    }
    out.x.resize(i.rows(), selected * n);
    for (std::size_t k = 0; k < selected; ++k)
      for (std::size_t j = 0; j < n; ++j)
        out.x.col(k * n + j) =
            (model.probes(k) / out.fr.col(j).array() - 1).matrix();
    result.push_back(std::move(out));
  }
  return result;
}
} // namespace kids::reduce
