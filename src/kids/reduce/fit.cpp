#include <algorithm>
#include <chrono>
#include <complex>
#include <kids/reduce/fit.h>
#include <limits>
#include <tula/algorithm/ei_numdiff.h>
#include <tula/algorithm/ei_stats.h>
#include <tula/ceres/fit.h>

namespace kids::reduce {
namespace {
namespace cu = tula::ceres_utils;
constexpr double nan = std::numeric_limits<double>::quiet_NaN();
struct Point {
    double f, i, q, wi{1}, wq{1}, sigma_i{1}, sigma_q{1};
};
template <class Range> bool finite(const Range &p) {
    return std::all_of(p.begin(), p.end(), [](double v) { return std::isfinite(v); });
}
struct D21 : ModelBase<D21> {
    enum Parameter { fp, Qr, fr, normI, normQ, slopeI, slopeQ };
    static constexpr std::array<std::string_view, 7> parameter_names{
        "fp", "Qr", "fr", "normI_d21", "normQ_d21", "slopeI", "slopeQ"};
    template <class T> static std::array<T, 2> response(double f, const T *p) {
        const auto x = (f - p[fr]) / p[fr];
        const auto den_i = 2. * p[Qr] * x;
        const auto den2 = 1. + den_i * den_i;
        const auto re = 1. / den2, im = -den_i / den2;
        const auto re2 = re * re - im * im, im2 = 2. * re * im;
        return {p[normI] * re2 - p[normQ] * im2 + p[slopeI], p[normI] * im2 + p[normQ] * re2 + p[slopeQ]};
    }
};
template <class Model> struct Residuals {
    const std::vector<Point> *points;
    template <class T> bool operator()(const T *p, T *r) const {
        for (const auto &v : *points) {
            const auto y = Model::evaluate(v.f, p);
            *r++ = (v.i - y[0]) / v.wi;
            *r++ = (v.q - y[1]) / v.wq;
        }
        return true;
    }
};
cu::LossOptions loss(const FitOptions &o) {
    return {o.loss == FitLoss::linear  ? cu::Loss::linear
            : o.loss == FitLoss::huber ? cu::Loss::huber
                                       : cu::Loss::cauchy,
            o.loss_scale};
}
// Uncertainty (not inverse uncertainty): retain the v1 arithmetic and boxcar
// intersection when the window is recentered between D21 and S21.
void window(std::vector<Point> &points, double center, const FitOptions &o) {
    const double width = center / o.window_qr;
    for (auto &v : points) {
        const double x = 2. / width * (v.f - center);
        if (o.window == FitWindow::boxcar) {
            if (!(v.f >= center - width / 2. && v.f < center + width / 2.))
                v.wi = v.wq = std::numeric_limits<double>::infinity();
        } else {
            const double e = o.window == FitWindow::none       ? 1.
                             : o.window == FitWindow::gaussian ? std::exp(x * x / 2.)
                                                               : std::sqrt(1. + x * x);
            v.wi = v.wq = e;
        }
    }
}
template <class Model, std::size_t N>
ceres::Solver::Summary optimize(const std::vector<Point> &points, std::array<double, N> &p,
                                const std::array<cu::Parameter, N> &settings, const FitOptions &o) {
    ceres::Problem problem;
    cu::configure_parameters(problem, p, settings);
    // V1 uses one residual group for the entire channel. Cauchy(2) is part of
    // that scientific contract, NOT pointwise robust outlier rejection.
    cu::add_autodiff<ceres::DYNAMIC, N>(problem, p, Residuals<Model>{&points}, loss(o),
                                        static_cast<int>(2 * points.size()));
    return cu::solve(problem, cu::dense_options(o.max_iterations));
}
std::vector<Point> derivative(const std::vector<Point> &points) {
    const Index n = points.size();
    Eigen::VectorXd f(n);
    Eigen::VectorXcd iq(n), smooth(n), deriv(n);
    for (Index k = 0; k < n; ++k) {
        f(k) = points[k].f;
        iq(k) = {points[k].i, points[k].q};
    }
    for (Index k = 2; k < n - 2; ++k) {
        const auto patch = iq.segment(k - 2, 5);
        smooth(k) = {tula::alg::median(patch.real()), tula::alg::median(patch.imag())};
    }
    smooth.head(2).setConstant(smooth(2));
    smooth.tail(2).setConstant(smooth(n - 3));
    tula::alg::gradient(smooth, f, deriv);
    auto result = points;
    for (Index k = 0; k < n; ++k) {
        result[k].i = deriv(k).real();
        result[k].q = deriv(k).imag();
    }
    return result;
}

ChannelFit fit(std::vector<Point> points, double input, const FitOptions &o, Index rejected) {
    using Model = S21WithGainLinTrend;
    constexpr auto count = Model::parameter_names.size();
    ChannelFit result;
    result.model = Model::schema();
    result.parameters.assign(count, nan);
    result.f_in = result.f_out = input;
    auto &d = result.diagnostics;
    d.samples = points.size();
    d.rejected_samples = rejected;
    d.initial_cost = d.final_cost = d.rms = d.seed_fr = d.seed_qr = d.first_pass_cost = nan;
    d.window_center = input;
    if (rejected)
        d.flags |= fit_invalid_data;
    if (points.size() < std::max(std::size_t{5}, count / 2 + 2)) {
        d.flags |= fit_insufficient_data | fit_unusable;
        return result;
    }
    // Only the derivative initializer needs distinct coordinates. Repeated
    // dwells remain separate observations in both S21 passes and diagnostics.
    // For the D21 seed alone, average their reduced I/Q with equal dwell weight.
    // Avoid the extra buffer for the usual single-visit sweep.
    std::vector<Point> seed_points;
    const bool repeated = std::adjacent_find(
        points.begin(), points.end(),
        [](const auto &a, const auto &b) { return a.f == b.f; }) != points.end();
    if (repeated) {
        for (std::size_t begin = 0; begin < points.size();) {
            auto end = begin + 1;
            while (end < points.size() && points[end].f == points[begin].f)
                ++end;
            auto point = points[begin];
            if (end - begin > 1) {
                Matrix iq(end - begin, 2);
                for (auto n = begin; n < end; ++n)
                    iq.row(n - begin) << points[n].i, points[n].q;
                const Eigen::RowVector2d mean = iq.colwise().mean();
                point.i = mean(0);
                point.q = mean(1);
            }
            seed_points.push_back(point);
            begin = end;
        }
        if (seed_points.size() < 5) { // five-point median/gradient initializer
            d.flags |= fit_insufficient_data | fit_unusable;
            return result;
        }
    }
    const double fmin = points.front().f, fmax = points.back().f;
    double scale = 0;
    for (const auto &v : points)
        scale = std::max(scale, std::hypot(v.i, v.q));
    d.iq_scale = scale; // diagnostics only; fitting stays in physical units
    if (!(scale > 0) || !std::isfinite(scale)) {
        d.flags |= fit_low_gain | fit_unusable;
        return result;
    }
    auto deriv = derivative(repeated ? seed_points : points);
    window(deriv, input, o);
    std::array<double, 7> seed{input, o.window_qr, input, 1., 0., 0., 0.};
    std::array<cu::Parameter, 7> seed_settings{};
    seed_settings[D21::fp] = cu::Parameter::getfixed(input);
    const auto seed_summary = optimize<D21>(deriv, seed, seed_settings, o);
    d.total_iterations = seed_summary.iterations.size();
    d.seed_qr = seed[D21::Qr];
    d.seed_fr = seed[D21::fr];
    if (seed_summary.termination_type != ceres::CONVERGENCE)
        d.flags |= seed_not_converged;
    const double limit = (5e8 / o.window_qr * o.large_offset_widths) * input / 5e8;
    if (seed[D21::fr] < fmin || seed[D21::fr] > fmax)
        d.flags |= seed_out_of_range;
    if (std::abs(seed[D21::fr] - input) > limit)
        d.flags |= seed_large_offset;
    if (seed[D21::Qr] < o.qr_min || seed[D21::Qr] > o.qr_max)
        d.flags |= seed_qr_out_of_range;
    if (!finite(seed)) {
        d.flags |= fit_unusable;
        return result;
    }
    std::array<double, count> p{};
    p[Model::fp] = input;
    p[Model::Qr] = o.window_qr;
    p[Model::Qc] = 5e4;
    p[Model::fr] = input;
    p[Model::normI] = 1.;
    window(points, input, o);
    if (!(d.flags & seed_out_of_range)) {
        p[Model::Qr] = seed[D21::Qr];
        p[Model::fr] = seed[D21::fr];
        p[Model::normI] = -seed[D21::normQ] * seed[D21::fr] / 2. / seed[D21::Qr] / seed[D21::Qr];
        p[Model::normQ] = +seed[D21::normI] * seed[D21::fr] / 2. / seed[D21::Qr] / seed[D21::Qr];
        p[Model::slopeI] = seed[D21::slopeI];
        p[Model::slopeQ] = seed[D21::slopeQ];
        if (!(d.flags & seed_large_offset)) {
            d.window_center = seed[D21::fr];
            window(points, seed[D21::fr], o);
        }
    }
    std::array<cu::Parameter, count> settings{};
    settings[Model::fp] = cu::Parameter::getfixed(input);
    settings[Model::Qr] = cu::Parameter::getfixed(p[Model::Qr]);
    settings[Model::Qc] = cu::Parameter::getfixed(1.);
    settings[Model::A] = cu::Parameter::getfixed(0.);
    // Uncertainty weighting is opt-in, never inferred from available std columns.
    // Apply it only to S21, as derivative errors are correlated.
    if (o.use_uncertainty)
        for (auto &v : points) {
            v.wi *= v.sigma_i;
            v.wq *= v.sigma_q;
        }
    if (!finite(p)) {
        d.flags |= fit_unusable;
        return result;
    }
    const auto first = optimize<Model>(points, p, settings, o);
    d.total_iterations += first.iterations.size();
    d.first_pass_cost = first.final_cost;
    if (!finite(p)) {
        d.flags |= fit_unusable;
        return result;
    }
    settings[Model::Qr] = {};
    // Static defaults were reapplied by v1 at EACH fit call. Preserve these
    // gain resets rather than silently warm-starting all values.
    settings[Model::normI].value = 1.;
    settings[Model::normQ].value = 0.;
    const auto second = optimize<Model>(points, p, settings, o);
    d.total_iterations += second.iterations.size();
    // V1 selected the first summary when worse by >10%, but kept the second
    // parameters. Preserve its flag/convergence behavior; expose the actual
    // returned-parameter cost and the first-pass cost separately.
    const bool first_better = second.final_cost > 1.1 * first.final_cost;
    if (first_better)
        d.flags |= fit_first_pass_better;
    const auto &selected = first_better ? first : second;
    d.initial_cost = second.initial_cost;
    d.final_cost = second.final_cost;
    d.iterations = second.iterations.size();
    d.termination = second.termination_type;
    d.usable = second.IsSolutionUsable() && finite(p);
    d.converged = selected.termination_type == ceres::CONVERGENCE;
    if (!d.converged)
        d.flags |= fit_not_converged;
    if (!d.usable) {
        d.flags |= fit_unusable;
        return result;
    }
    if (p[Model::fr] < fmin || p[Model::fr] > fmax)
        d.flags |= fit_out_of_range;
    if (std::abs(p[Model::fr] - input) > limit)
        d.flags |= fit_large_offset;
    if (p[Model::Qr] < o.qr_min || p[Model::Qr] > o.qr_max)
        d.flags |= fit_qr_out_of_range;
    if (std::hypot(p[Model::normI], p[Model::normQ]) < o.min_gain)
        d.flags |= fit_low_gain;
    result.parameters.assign(p.begin(), p.end());
    double sum = 0;
    for (const auto &v : points) {
        const auto y = Model::evaluate(v.f, p.data());
        sum += std::pow(y[0] - v.i, 2) + std::pow(y[1] - v.q, 2);
    }
    d.rms = std::sqrt(sum / (2 * points.size()));
    if (!(d.flags & (fit_out_of_range | fit_large_offset)))
        result.f_out = p[Model::fr];
    return result;
}
} // namespace

void validate_fit_options(const FitOptions &o) {
    if (o.model != S21WithGainLinTrend::name)
        throw Error(ErrorCode::input, "only gainlintrend fitting is supported");
    for (double v : {o.window_qr, o.qr_min, o.qr_max, o.loss_scale, o.large_offset_widths})
        if (!std::isfinite(v) || v <= 0)
            throw Error(ErrorCode::input, "fit scales and Q bounds must be positive finite");
    if (o.qr_min >= o.qr_max || !std::isfinite(o.min_gain) || o.min_gain < 0 ||
        o.max_iterations <= 0)
        throw Error(ErrorCode::input, "invalid fit limits or iteration count");
    if (o.window != FitWindow::none && o.window != FitWindow::boxcar &&
        o.window != FitWindow::gaussian && o.window != FitWindow::lorentzian)
        throw Error(ErrorCode::input, "invalid fit window");
    if (o.loss != FitLoss::linear && o.loss != FitLoss::huber && o.loss != FitLoss::cauchy)
        throw Error(ErrorCode::input, "invalid fit loss");
}
ChannelFit fit_channel(std::span<const double> frequency, std::span<const double> i,
                       std::span<const double> q, double input, const FitOptions &o,
                       std::span<const double> sigma_i, std::span<const double> sigma_q) {
    const auto start = std::chrono::steady_clock::now();
    validate_fit_options(o);
    if (frequency.size() != i.size() || i.size() != q.size() ||
        i.size() > static_cast<std::size_t>(std::numeric_limits<int>::max() / 2) ||
        (o.use_uncertainty && (sigma_i.size() != i.size() || sigma_q.size() != i.size())))
        throw Error(ErrorCode::shape,
                    "frequency, I/Q and error vectors must have matching lengths");
    if (!std::isfinite(input) || input <= 0)
        throw Error(ErrorCode::frequency, "input tone must be positive finite Hz");
    std::vector<Point> points;
    Index rejected = 0;
    for (std::size_t n = 0; n < i.size(); ++n) {
        if (!std::isfinite(frequency[n]) || frequency[n] <= 0 || !std::isfinite(i[n]) ||
            !std::isfinite(q[n]) ||
            (o.use_uncertainty &&
             (!std::isfinite(sigma_i[n]) || !std::isfinite(sigma_q[n]) || sigma_i[n] <= 0 ||
              sigma_q[n] <= 0 || !std::isfinite(1 / sigma_i[n]) ||
              !std::isfinite(1 / sigma_q[n])))) {
            ++rejected;
            continue;
        }
        points.push_back({frequency[n], i[n], q[n], 1, 1, o.use_uncertainty ? sigma_i[n] : 1,
                          o.use_uncertainty ? sigma_q[n] : 1});
    }
    // Sort paired coordinates, I/Q and uncertainties only in this owned buffer.
    // The block's probe axis, raw arrays and ReducedSweep stay in acquisition order.
    const auto by_frequency = [](const auto &a, const auto &b) { return a.f < b.f; };
    if (!std::is_sorted(points.begin(), points.end(), by_frequency))
        std::stable_sort(points.begin(), points.end(), by_frequency);
    auto result = fit(std::move(points), input, o, rejected);
    result.diagnostics.elapsed_seconds =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    return result;
}
} // namespace kids::reduce
