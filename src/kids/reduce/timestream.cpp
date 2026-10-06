#include <kids/model/gainlintrend.h>
#include <kids/reduce/timestream.h>

#include <algorithm>
#include <cctype>
#include <cmath>
#include <limits>
#include <unordered_set>

namespace kids::reduce {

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
  const auto expected = S21WithGainLinTrend::schema();
  if (input.model.name != expected.name ||
      input.model.version != expected.version)
    throw Error(ErrorCode::model_params,
                "unsupported numerical model: " + input.model.name);
  if (input.model.parameters.size() != expected.parameters.size())
    throw Error(ErrorCode::model_params,
                "parameter count does not match the numerical model");
  std::array<Index, S21WithGainLinTrend::parameter_count> fields;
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
  cal.accumlen = input.accumlen;
  cal.model = input.model;
  cal.parameters.resize(order.size(), input.parameters.cols());
  cal.f_in_hz.resize(order.size());
  if (input.f_out_hz.size())
    cal.f_out_hz.resize(order.size());
  if (!input.fit_flags.empty())
    cal.fit_flags.resize(order.size());
  coefficients_.resize(7, order.size());
  flags_.setZero(order.size());
  for (Eigen::Index c = 0; c < static_cast<Eigen::Index>(order.size()); ++c) {
    const auto stored = input.parameters.row(order[c]);
    Eigen::Array<double, S21WithGainLinTrend::parameter_count, 1> row;
    for (std::size_t p = 0; p < fields.size(); ++p)
      row(p) = stored(fields[p]);
    const auto f = input.f_in_hz(order[c]);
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
    if (!coefficients_.col(c).allFinite() || norm2 <= 0 || row(P::Qc) == 0) {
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
                Eigen::Ref<Mask> flags, SolveWorkspace &w) {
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
  for (Eigen::Index s = 0; s < i.rows(); ++s) {
    for (Eigen::Index ch = 0; ch < i.cols(); ++ch) {
      std::uint8_t flag = valid;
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
      flags(s, ch) = flag;
      if (flag) {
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
  return result;
}

TimeStreamSolverResult
TimeStreamSolver::operator()(TimestreamView input, double normalization) const {
  return solve_timestream(input.I(), input.Q(), *this, normalization);
}
} // namespace kids::reduce
