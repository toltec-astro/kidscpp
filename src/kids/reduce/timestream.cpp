#include <kids/model/gainlintrend.h>
#include <kids/model/physical.h>
#include <kids/model/flags.h>
#include <complex>
#include <numbers>
#include <kids/reduce/timestream.h>
#include <kids/model/joint.h>
#include <kids/data/acquisition.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <unordered_set>

namespace kids::reduce {

ModelParamsTable bind_model_params(ModelParamsTable table, const BlockIndex &index,
                                   Index block) {
  validate_index(index);
  if (block < 0 || block >= index.block_table.size())
    throw Error(ErrorCode::selection, "model parameters require an acquired block");
  const auto row = index.block_table[block];
  if (row.chan_start == row.chan_end)
    throw Error(ErrorCode::selection, "model binding requires the block channel axis");
  const std::span<const Index> channels(index.chan_axis.chan.data() + row.chan_start,
                                       row.chan_end - row.chan_start);
  (void)select_channels(table.channels);
  // A selected-channel ECSV may describe only a subset of the block's tones.
  (void)select_channels(channels, table.channels);
  table.block = block;
  table.source_token = index.source_token;
  return table;
}

void validate_model_schema(const ModelSchema &schema) {
  if (schema.name.empty() || schema.version == 0 || schema.parameters.empty())
    throw Error(
        ErrorCode::model_params,
        "model schema requires a name, positive version and parameters");
  std::unordered_set<std::string> names;
  for (const auto &p : schema.parameters) {
    if (p.name.empty() ||
        !(std::isalpha(static_cast<unsigned char>(p.name[0])) ||
          p.name[0] == '_') ||
        !std::all_of(
            p.name.begin(), p.name.end(),
            [](unsigned char c) { return std::isalnum(c) || c == '_'; }) ||
        !names.insert(p.name).second || p.name == "f_in" || p.name == "f_out" ||
        p.name == "flag" || p.name == "chan" || p.name == "channel_id")
      throw Error(ErrorCode::model_params,
                  "invalid, duplicate or reserved model parameter: " + p.name);
  }
}

TimeStreamSolver::TimeStreamSolver(const ModelParamsTable &input,
                                   std::span<const Index> channels) {
  using P = S21WithGainLinTrend;
  validate_model_schema(input.model);
  const bool affine = input.model.name == KidsSweepWithAffineGain::name;
  const bool delay = input.model.name == KidsSweepWithDelayGain::name;
  const bool physical = affine || delay;
  const auto expected = affine ? KidsSweepWithAffineGain::schema(input.model.version)
                        : delay ? KidsSweepWithDelayGain::schema(input.model.version)
                                : S21WithGainLinTrend::schema();
  if (input.model.name != expected.name ||
      input.model.version != expected.version)
    throw Error(ErrorCode::model_params,
                "unsupported numerical model: " + input.model.name);
  if (input.model.parameters.size() != expected.parameters.size())
    throw Error(ErrorCode::model_params,
                "parameter count does not match the numerical model");
  std::vector<Index> fields(expected.parameters.size());
  for (std::size_t p = 0; p < expected.parameters.size(); ++p) {
    auto it = std::find(input.model.parameters.begin(),
                        input.model.parameters.end(), expected.parameters[p]);
    if (it == input.model.parameters.end())
      throw Error(ErrorCode::model_params,
                  "missing parameter or incompatible unit: " +
                      expected.parameters[p].name);
    fields[p] = std::distance(input.model.parameters.begin(), it);
  }
  const auto n = static_cast<Eigen::Index>(input.channels.size());
  if (input.parameters.rows() != n ||
      input.parameters.cols() !=
          static_cast<Index>(input.model.parameters.size()) ||
      input.f_in_hz.size() != n ||
      (input.f_out_hz.size() && input.f_out_hz.size() != n) ||
      (!input.fit_flags.empty() &&
       input.fit_flags.size() != input.channels.size())) {
    throw Error(ErrorCode::shape,
                "model_params arrays must match channels and model schema");
  }
  for (const auto &group : input.joint_models) {
    for (std::size_t k = 0; k < group.channels.size(); ++k) {
      auto it = std::find(input.channels.begin(), input.channels.end(), group.channels[k]);
      if (it == input.channels.end() || group.model.probes.size() <= static_cast<Index>(k) ||
          input.f_in_hz(std::distance(input.channels.begin(), it)) != group.model.probes(k))
        throw Error(ErrorCode::model_params, "joint group differs from model channel/probe identities");
    }
  }
  const auto order = select_channels(input.channels, channels);
  if (channels.empty() && n != 0) {
    throw Error(ErrorCode::selection,
                "preparing model_params requires explicit input channel IDs");
  }
  if (input.accumlen &&
      (!std::isfinite(*input.accumlen) || *input.accumlen <= 0)) {
    throw Error(ErrorCode::normalization,
                "model_params accumulation length must be positive and finite");
  }
  auto &cal = model_params_;
  cal.channels.assign(channels.begin(), channels.end());
  cal.source = input.source;
  cal.block = input.block;
  cal.source_token = input.source_token;
  cal.accumlen = input.accumlen;
  cal.model = input.model;
  cal.joint_models = input.joint_models;
  cal.parameters.resize(order.size(), input.parameters.cols());
  cal.f_in_hz.resize(order.size());
  if (input.f_out_hz.size())
    cal.f_out_hz.resize(order.size());
  if (!input.fit_flags.empty())
    cal.fit_flags.resize(order.size());
  coefficients_.resize(7, order.size());
  flags_.setZero(order.size());
  b_.setZero(order.size());
  for (Eigen::Index c = 0; c < static_cast<Eigen::Index>(order.size()); ++c) {
    const auto stored = input.parameters.row(order[c]);
    if (!input.fit_flags.empty() && (input.fit_flags[order[c]] & (fit_unusable | fit_joint_required)))
      flags_(c) |= unusable_model;
    Eigen::Array<double, S21WithGainLinTrend::parameter_count, 1> row;
    row.setZero();
    const auto f = input.f_in_hz(order[c]);
    if (physical) {
      // Prepare the physical inverse in the existing vectorized arithmetic.
      // Keep the original schema/parameters in model_params_, never relabel them.
      auto value = [&](std::size_t p) { return stored(fields[p]); };
      using F = KidsSweepWithAffineGain;
      if (input.model.version == 2) b_(c) = value(F::b);
      if (!std::isfinite(b_(c)) || b_(c) < 0) flags_(c) |= nonphysical_model | unusable_model;
      const auto df = f - value(F::f_g);
      std::complex<double> h(value(F::H0_re), value(F::H0_im));
      if (affine)
        h += std::complex<double>(value(F::H1_re), value(F::H1_im)) * df;
      else
        h *= std::exp(std::complex<double>(value(KidsSweepWithDelayGain::a),
                       -2 * std::numbers::pi * value(KidsSweepWithDelayGain::tau)) * df);
      row(P::fp) = value(F::f_g);
      row(P::fr) = value(F::fr);
      row(P::Qr) = 0.5 / value(F::r);
      row(P::Qc) = 0.5 / value(F::c_re);
      row(P::A) = value(F::c_im) / value(F::c_re);
      row(P::interceptI) = h.real();
      row(P::interceptQ) = h.imag();
      row(P::normI) = -h.real();
      row(P::normQ) = -h.imag();
      if (!stored.allFinite() || value(F::r) <= 0 || value(F::fr) <= 0 ||
          value(F::f_g) <= 0 || value(F::c_re) <= 0)
        flags_(c) |= nonphysical_model | unusable_model;
    } else {
      for (std::size_t p = 0; p < fields.size(); ++p)
        row(p) = stored(fields[p]);
    }
    const auto norm2 =
        row(P::normI) * row(P::normI) + row(P::normQ) * row(P::normQ);
    if (!row.allFinite() || !std::isfinite(f) || f <= 0 || row(P::fp) <= 0 ||
        row(P::Qr) <= 0 || row(P::Qc) <= 0 || row(P::fr) <= 0 ||
        !std::isfinite(norm2) || norm2 <= 0) {
      flags_(c) |= nonphysical_model;
    }
    cal.parameters.row(c) = stored;
    cal.f_in_hz(c) = f;
    if (input.f_out_hz.size())
      cal.f_out_hz(c) = input.f_out_hz(order[c]);
    if (!input.fit_flags.empty())
      cal.fit_flags[c] = input.fit_flags[order[c]];
    coefficients_.col(c) << row(P::interceptI) +
                                (f - row(P::fp)) * row(P::slopeI),
        row(P::interceptQ) + (f - row(P::fp)) * row(P::slopeQ), row(P::normI),
        row(P::normQ), norm2, row(P::Qc), row(P::A);
    // Qr and fr are fit diagnostics, not operands of this inverse. Preserve
    // computable results even when they are nonphysical, as v1 did.
    if ((flags_(c) & unusable_model) || !coefficients_.col(c).allFinite() || norm2 <= 0 || row(P::Qc) == 0) {
      flags_(c) |= unusable_model;
      // Safe vectorized operands; the channel is replaced by flagged NaN
      // below, without contaminating neighboring channels or dropping it.
      coefficients_.col(c) << 0, 0, 1, 0, 1, 1, 0;
    }
  }
}

double iq_normalization(double data, double model_params) {
  if (!std::isfinite(data) || !std::isfinite(model_params) || data <= 0 ||
      model_params <= 0) {
    throw Error(ErrorCode::normalization,
                "accumulation lengths must be positive and finite");
  }
  auto ratio = data / model_params;
  if (!std::isfinite(ratio) || ratio <= 0) {
    throw Error(ErrorCode::normalization, "invalid I/Q normalization ratio");
  }
  return ratio;
}

void SolveWorkspace::resize(Eigen::Index samples, Eigen::Index channels) {
  for (auto *m : {&di, &dq, &u, &v, &denominator}) {
    m->resize(samples, channels);
  }
}

void solve_into(Samples i, Samples q, const TimeStreamSolver &cal,
                double normalization, Output x, Output r,
                Eigen::Ref<Mask> flags, SolveWorkspace &w, SampleAcceptance acceptance) {
  if (i.rows() != q.rows() || i.cols() != q.cols() ||
      i.cols() != cal.channels() || x.rows() != i.rows() ||
      x.cols() != i.cols() || r.rows() != i.rows() || r.cols() != i.cols() ||
      flags.rows() != i.rows() || flags.cols() != i.cols()) {
    throw Error(
        ErrorCode::shape,
        "timestream inputs, outputs and model_params have incompatible shapes");
  }
  if (!std::isfinite(normalization) || normalization <= 0) {
    throw Error(ErrorCode::normalization,
                "I/Q normalization must be positive and finite");
  }
  if (i.size() == 0) {
    return;
  }
  // The API deliberately permits only nonoverlapping outputs. Account for
  // outer strides (including matrix blocks) when validating address ranges.
  auto range = [](const auto &m) {
    auto begin = reinterpret_cast<std::uintptr_t>(m.data());
    if (m.size() == 0) {
      return std::pair{begin, begin};
    }
    auto bytes = static_cast<std::uintptr_t>((m.rows() - 1) * m.outerStride() +
                                             m.cols()) *
                 sizeof(double);
    return std::pair{begin, begin + bytes};
  };
  auto overlaps = [&](const auto &a, const auto &b) {
    auto [a0, a1] = range(a);
    auto [b0, b1] = range(b);
    return a0 < b1 && b0 < a1;
  };
  if (overlaps(x, r) || overlaps(x, i) || overlaps(x, q) || overlaps(r, i) ||
      overlaps(r, q)) {
    throw Error(ErrorCode::input,
                "solve outputs must not alias each other or input samples");
  }
  for (const auto *m : {&w.di, &w.dq, &w.u, &w.v, &w.denominator}) {
    if (overlaps(*m, i) || overlaps(*m, q) || overlaps(*m, x) ||
        overlaps(*m, r)) {
      throw Error(ErrorCode::input,
                  "solve workspace must not alias input or output samples");
    }
  }
  w.resize(i.rows(), i.cols());
  enum Coefficient {
    offset_i,
    offset_q,
    gain_i,
    gain_q,
    gain_norm2,
    quality_c,
    asymmetry
  };
  const auto &c = cal.coefficients();
  w.di = (i.array() / normalization).rowwise() - c.row(offset_i).array();
  w.dq = (q.array() / normalization).rowwise() - c.row(offset_q).array();
  w.u = (w.di.array().rowwise() * c.row(gain_i).array() +
         w.dq.array().rowwise() * c.row(gain_q).array())
            .rowwise() /
        c.row(gain_norm2).array();
  w.v = (w.dq.array().rowwise() * c.row(gain_i).array() -
         w.di.array().rowwise() * c.row(gain_q).array())
            .rowwise() /
        c.row(gain_norm2).array();
  w.denominator = ((w.u.array().square() + w.v.array().square()).rowwise() *
                   c.row(quality_c).array()) *
                  2.0;
  x = (w.u.array().rowwise() * c.row(asymmetry).array() - w.v.array()) /
      w.denominator.array();
  r = (w.v.array().rowwise() * c.row(asymmetry).array() + w.u.array()) /
      w.denominator.array();
  const auto nan = std::numeric_limits<double>::quiet_NaN();
  const bool physical = cal.model_params().model.name != S21WithGainLinTrend::name;
  for (Eigen::Index s = 0; s < i.rows(); ++s) {
    for (Eigen::Index ch = 0; ch < i.cols(); ++ch) {
      std::uint16_t flag = valid;
      if (!std::isfinite(i(s, ch)) || !std::isfinite(q(s, ch))) {
        flag |= nonfinite_input;
      }
      if (cal.flags()(ch) & unusable_model) {
        flags(s, ch) = flag | invalid_model;
        x(s, ch) = r(s, ch) = nan;
        w.u(s, ch) = w.v(s, ch) = nan;
        continue;
      }
      if (w.denominator(s, ch) == 0.0) {
        flag |= singular_response;
      }
      if (!std::isfinite(w.denominator(s, ch)) || !std::isfinite(x(s, ch)) ||
          !std::isfinite(r(s, ch))) {
        flag |= nonfinite_output;
      }
      if (physical) {
        const auto driven = x(s, ch), loss = r(s, ch);
        if (cal.b()(ch) != 0.) {
          const auto state_norm = loss * loss + driven * driven;
          const auto slope = 1. + 2. * cal.b()(ch) * driven / (state_norm * state_norm);
          x(s, ch) = driven - cal.b()(ch) / state_norm;
          if (std::isfinite(slope) && slope <= 0.) flag |= unstable_response;
          if (!std::isfinite(slope) || !std::isfinite(x(s, ch))) flag |= nonfinite_output;
        }
        if (std::isfinite(loss) && std::isfinite(x(s, ch)) && (loss <= 0. || x(s, ch) <= -1.))
          flag |= outside_domain;
      }
      flags(s, ch) = flag;
      if (flag & sample_exclusion_mask(acceptance)) {
        x(s, ch) = nan;
        r(s, ch) = nan;
      }
    }
  }
}

TimeStreamSolverResult solve_timestream(Samples i, Samples q,
                                        const TimeStreamSolver &cal,
                                        double normalization) {
  TimeStreamSolverResult result{Matrix(i.rows(), i.cols()),
                                Matrix(i.rows(), i.cols()),
                                Mask(i.rows(), i.cols())};
  SolveWorkspace workspace;
  solve_into(i, q, cal, normalization, result.x, result.r, result.flags,
             workspace);
  result.joint = solve_joint_timestream(i, q, cal, normalization);
  return result;
}

TimeStreamSolverResult
TimeStreamSolver::operator()(TimestreamView input, double normalization) const {
  return solve_timestream(input.I(), input.Q(), *this, normalization);
}
} // namespace kids::reduce
