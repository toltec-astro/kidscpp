#include <kids/reduction/timestream.h>
#include <kids/reduction/model.h>

#include <cmath>
#include <limits>
#include <unordered_set>
#include <algorithm>
#include <cctype>

namespace kids::reduction {

void validate_model_schema(const ModelSchema &schema) {
    if (schema.name.empty() || schema.version == 0 || schema.parameters.empty())
        throw Error(ErrorCode::calibration, "model schema requires a name, positive version and parameters");
    std::unordered_set<std::string> names;
    for (const auto &p : schema.parameters) {
        if (p.name.empty() || !(std::isalpha(static_cast<unsigned char>(p.name[0])) || p.name[0] == '_') ||
            !std::all_of(p.name.begin(), p.name.end(), [](unsigned char c) { return std::isalnum(c) || c == '_'; }) ||
            !names.insert(p.name).second || p.name == "f_in" || p.name == "f_out" || p.name == "flag" ||
            p.name == "chan" || p.name == "channel_id")
            throw Error(ErrorCode::calibration, "invalid, duplicate or reserved model parameter: " + p.name);
    }
}

PreparedCalibration prepare_calibration(const Calibration &input, std::span<const Index> channels) {
    validate_model_schema(input.model);
    const auto expected = S21WithGainLinTrend::schema();
    if (input.model.name != expected.name || input.model.version != expected.version)
        throw Error(ErrorCode::calibration, "unsupported numerical model: " + input.model.name);
    if (input.model.parameters.size() != expected.parameters.size())
        throw Error(ErrorCode::calibration, "parameter count does not match the numerical model");
    std::array<Index, S21WithGainLinTrend::parameter_count> fields;
    for (std::size_t p = 0; p < expected.parameters.size(); ++p) {
        auto it = std::find(input.model.parameters.begin(), input.model.parameters.end(), expected.parameters[p]);
        if (it == input.model.parameters.end())
            throw Error(ErrorCode::calibration, "missing parameter or incompatible unit: " + expected.parameters[p].name);
        fields[p] = std::distance(input.model.parameters.begin(), it);
    }
    const auto n = static_cast<Eigen::Index>(input.channels.size());
    if (input.parameters.rows() != n || input.parameters.cols() != static_cast<Index>(input.model.parameters.size()) ||
        input.f_in_hz.size() != n || (input.f_out_hz.size() && input.f_out_hz.size() != n) ||
        (!input.fit_flags.empty() && input.fit_flags.size() != input.channels.size())) {
        throw Error(ErrorCode::shape, "calibration arrays must match channels and model schema");
    }
    const auto order = select_channels(input.channels, channels);
    if (channels.empty() && n != 0) {
        throw Error(ErrorCode::selection,
                    "preparing calibration requires explicit input channel IDs");
    }
    if (input.accumlen && (!std::isfinite(*input.accumlen) || *input.accumlen <= 0)) {
        throw Error(ErrorCode::normalization,
                    "calibration accumulation length must be positive and finite");
    }
    PreparedCalibration result;
    auto &cal = result.calibration_;
    cal.channels.assign(channels.begin(), channels.end());
    cal.source = input.source;
    cal.accumlen = input.accumlen;
    cal.model = input.model;
    cal.parameters.resize(order.size(), input.parameters.cols());
    cal.f_in_hz.resize(order.size());
    if (input.f_out_hz.size()) cal.f_out_hz.resize(order.size());
    if (!input.fit_flags.empty()) cal.fit_flags.resize(order.size());
    result.coefficients_.resize(7, order.size());
    result.flags_.setZero(order.size());
    for (Eigen::Index c = 0; c < static_cast<Eigen::Index>(order.size()); ++c) {
        const auto stored = input.parameters.row(order[c]);
        Eigen::Array<double, S21WithGainLinTrend::parameter_count, 1> row;
        for (std::size_t p = 0; p < fields.size(); ++p) row(p) = stored(fields[p]);
        const auto f = input.f_in_hz(order[c]);
        const auto norm2 = row(5) * row(5) + row(6) * row(6);
        if (!row.allFinite() || !std::isfinite(f) || f <= 0 || row(0) <= 0 || row(1) <= 0 ||
            row(2) <= 0 || row(3) <= 0 || !std::isfinite(norm2) || norm2 <= 0) {
            result.flags_(c) |= nonphysical_model;
        }
        cal.parameters.row(c) = stored;
        cal.f_in_hz(c) = f;
        if (input.f_out_hz.size()) cal.f_out_hz(c) = input.f_out_hz(order[c]);
        if (!input.fit_flags.empty()) cal.fit_flags[c] = input.fit_flags[order[c]];
        result.coefficients_.col(c) << row(9) + (f - row(0)) * row(7),
            row(10) + (f - row(0)) * row(8), row(5), row(6), norm2, row(2), row(4);
        // Qr and fr are fit diagnostics, not operands of this inverse. Preserve
        // computable results even when they are nonphysical, as v1 did.
        if (!result.coefficients_.col(c).allFinite() || norm2 <= 0 || row(2) == 0) {
            result.flags_(c) |= unusable_model;
            // Safe vectorized operands; the channel is replaced by flagged NaN
            // below, without contaminating neighboring channels or dropping it.
            result.coefficients_.col(c) << 0, 0, 1, 0, 1, 1, 0;
        }
    }
    return result;
}

double iq_normalization(double data, double calibration) {
    if (!std::isfinite(data) || !std::isfinite(calibration) || data <= 0 || calibration <= 0) {
        throw Error(ErrorCode::normalization, "accumulation lengths must be positive and finite");
    }
    auto ratio = data / calibration;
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

void solve_into(Samples i, Samples q, const PreparedCalibration &cal, double normalization,
                Output x, Output r, Eigen::Ref<Mask> flags, SolveWorkspace &w) {
    if (i.rows() != q.rows() || i.cols() != q.cols() || i.cols() != cal.channels() ||
        x.rows() != i.rows() || x.cols() != i.cols() || r.rows() != i.rows() ||
        r.cols() != i.cols() || flags.rows() != i.rows() || flags.cols() != i.cols()) {
        throw Error(ErrorCode::shape,
                    "timestream inputs, outputs and calibration have incompatible shapes");
    }
    if (!std::isfinite(normalization) || normalization <= 0) {
        throw Error(ErrorCode::normalization, "I/Q normalization must be positive and finite");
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
        auto bytes = static_cast<std::uintptr_t>((m.rows() - 1) * m.outerStride() + m.cols()) *
                     sizeof(double);
        return std::pair{begin, begin + bytes};
    };
    auto overlaps = [&](const auto &a, const auto &b) {
        auto [a0, a1] = range(a);
        auto [b0, b1] = range(b);
        return a0 < b1 && b0 < a1;
    };
    if (overlaps(x, r) || overlaps(x, i) || overlaps(x, q) || overlaps(r, i) || overlaps(r, q)) {
        throw Error(ErrorCode::input, "solve outputs must not alias each other or input samples");
    }
    for (const auto *m : {&w.di, &w.dq, &w.u, &w.v, &w.denominator}) {
        if (overlaps(*m, i) || overlaps(*m, q) || overlaps(*m, x) || overlaps(*m, r)) {
            throw Error(ErrorCode::input, "solve workspace must not alias input or output samples");
        }
    }
    w.resize(i.rows(), i.cols());
    const auto &c = cal.coefficients();
    w.di = (i.array() / normalization).rowwise() - c.row(0).array();
    w.dq = (q.array() / normalization).rowwise() - c.row(1).array();
    w.u = (w.di.array().rowwise() * c.row(2).array() + w.dq.array().rowwise() * c.row(3).array())
              .rowwise() /
          c.row(4).array();
    w.v = (w.dq.array().rowwise() * c.row(2).array() - w.di.array().rowwise() * c.row(3).array())
              .rowwise() /
          c.row(4).array();
    w.denominator =
        ((w.u.array().square() + w.v.array().square()).rowwise() * c.row(5).array()) * 2.0;
    x = (w.u.array().rowwise() * c.row(6).array() - w.v.array()) / w.denominator.array();
    r = (w.v.array().rowwise() * c.row(6).array() + w.u.array()) / w.denominator.array();
    const auto nan = std::numeric_limits<double>::quiet_NaN();
    for (Eigen::Index s = 0; s < i.rows(); ++s) {
        for (Eigen::Index ch = 0; ch < i.cols(); ++ch) {
            std::uint8_t flag = valid;
            if (!std::isfinite(i(s, ch)) || !std::isfinite(q(s, ch))) {
                flag |= nonfinite_input;
            }
            if (cal.flags()(ch) & unusable_model) {
                flags(s, ch) = flag | invalid_calibration;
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

SolvedTimeStream solve_timestream(Samples i, Samples q, const PreparedCalibration &cal,
                                  double normalization) {
    SolvedTimeStream result{Matrix(i.rows(), i.cols()), Matrix(i.rows(), i.cols()),
                            Mask(i.rows(), i.cols())};
    SolveWorkspace workspace;
    solve_into(i, q, cal, normalization, result.x, result.r, result.flags, workspace);
    return result;
}

} // namespace kids::reduction
