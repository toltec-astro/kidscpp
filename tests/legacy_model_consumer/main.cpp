// Optional audit against original v1 equations, without vendoring that source.
// Both paths run under the SAME Ceres/toolchain to distinguish a refactor bug
// from differences between the archived executable and today's solver build.
#include <kids/reduction/fit.h>
#include LEGACY_MODEL_HEADER
#include <fstream>
#include <iostream>
#include <numbers>
#include <tula/algorithm/ei_numdiff.h>
#include <tula/algorithm/ei_stats.h>

namespace kr = kids::reduction;
using Setting = tula::alg::ceresfit::ParamSetting<>;
void require(bool ok) {
    if (!ok)
        throw std::runtime_error("original model/new model conformance failed");
}
void compare(const Eigen::VectorXd &f, const Eigen::VectorXcd &iq, double tone) {
    const auto n = f.size();
    Eigen::VectorXd i = iq.real(), q = iq.imag();
    kr::FitOptions options;
    const auto current = kr::fit_channel({f.data(), std::size_t(n)}, {i.data(), std::size_t(n)},
                                         {q.data(), std::size_t(n)}, tone, options);
    Eigen::VectorXcd smoothed(n), derivative(n), errors(n);
    for (Eigen::Index k = 2; k < n - 2; ++k) {
        const auto patch = iq.segment(k - 2, 5);
        smoothed(k) = {tula::alg::median(patch.real()), tula::alg::median(patch.imag())};
    }
    smoothed.head(2).setConstant(smoothed(2));
    smoothed.tail(2).setConstant(smoothed(n - 3));
    tula::alg::gradient(smoothed, f, derivative);
    auto window = [&](double center) {
        for (Eigen::Index k = 0; k < n; ++k) {
            const auto x = 2. / (center / 20000.) * (f(k) - center);
            const auto e = std::sqrt(1 + x * x);
            errors(k) = {e, e};
        }
    };
    window(tone);
    Eigen::VectorXd seed = Eigen::VectorXd::Zero(7);
    seed[0] = tone;
    seed[1] = 20000;
    seed[2] = tone;
    const auto [seed_ok, seed_summary] =
        tula::alg::ceresfit::fit<kids::Model<kids::SweepModel::D21>>(
            f, derivative, errors, seed, {{"fp", Setting::getfixed(tone)}});
    require(seed[1] == current.diagnostics.seed_qr && seed[2] == current.diagnostics.seed_fr);
    using Model = kids::Model<kids::SweepModel::S21WithGainLinTrend>;
    Eigen::VectorXd p = Eigen::VectorXd::Zero(Model::NP);
    p[0] = tone;
    p[1] = 20000;
    p[2] = 50000;
    p[3] = tone;
    p[5] = 1;
    const double offset = 6 * (tone / 20000.);
    unsigned flags = seed_ok ? 0 : 4;
    const bool outside = seed[2] < f.minCoeff() || seed[2] > f.maxCoeff();
    const bool distant = std::abs(seed[2] - tone) > offset;
    if (outside)
        flags |= 8;
    if (distant)
        flags |= 2;
    if (seed[1] < 500 || seed[1] > 50000)
        flags |= 16;
    if (!outside) {
        p[1] = seed[1];
        p[3] = seed[2];
        {
            p[5] = -seed[4] * seed[2] / 2. / seed[1] / seed[1];
            p[6] = seed[3] * seed[2] / 2. / seed[1] / seed[1];
        }
        {
            p[7] = seed[5];
            p[8] = seed[6];
        }
        if (!distant)
            window(seed[2]);
    }
    tula::alg::ceresfit::ParamSettings<> settings{{"fp", Setting::getfixed(tone)},
                                                  {"Qr", Setting::getfixed(p[1])},
                                                  {"Qc", Setting::getfixed(1.)},
                                                  {"A", Setting::getfixed(0.)}};
    {
        settings["normI"] = {p[5]};
        settings["normQ"] = {p[6]};
    }
    {
        settings["slopeI"] = {p[7]};
        settings["slopeQ"] = {p[8]};
    }
    const auto [first_ok, first] = tula::alg::ceresfit::fit<Model>(f, iq, errors, p, settings);
    const auto [second_ok, second] =
        tula::alg::ceresfit::fit<Model>(f, iq, errors, p,
                                        {{"fp", Setting::getfixed(tone)},
                                         {"Qc", Setting::getfixed(1.)},
                                         {"A", Setting::getfixed(0.)}});
    const bool prefer_first = second.final_cost > 1.1 * first.final_cost;
    if (prefer_first)
        flags |= 1;
    if (!(prefer_first ? first_ok : second_ok))
        flags |= 64;
    if (p[3] < f.minCoeff() || p[3] > f.maxCoeff())
        flags |= 128;
    if (std::abs(p[3] - tone) > offset)
        flags |= 32;
    if (p[1] < 500 || p[1] > 50000)
        flags |= 256;
    if (std::hypot(p[5], p[6]) < 1)
        flags |= 512;
    require(current.diagnostics.flags == flags);
    const auto output = flags & (32 | 128) ? tone : p[3];
    require(current.f_out == output);
    // Independent legacy evaluator versus the canonical representation.
    std::vector<double> legacy(2 * n);
    Model::_eval(p.data(), legacy.data(), n, f.data());
    for (Eigen::Index k = 0; k < n; ++k) {
        auto y = kr::S21WithGainLinTrend::evaluate(f(k), current.parameters.data());
        for (int j = 0; j < 2; ++j)
            require(std::abs(y[j] - legacy[2 * k + j]) <=
                    1e-8 * std::max(1., std::abs(legacy[2 * k + j])));
    }
}
int main() try {
    std::ifstream input(FIT_FIXTURE);
    require(bool(input));
    std::size_t cases;
    input >> cases;
    for (std::size_t k = 0; k < cases; ++k) {
        std::size_t n;
        double tone, unused;
        input >> n >> tone >> unused >> unused;
        for (int p = 0; p < kr::S21WithGainLinTrend::parameter_count; ++p)
            input >> unused;
        Eigen::VectorXd f(n);
        Eigen::VectorXcd iq(n);
        for (std::size_t j = 0; j < n; ++j) {
            double i, q;
            input >> f(j) >> i >> q;
            iq(j) = {i, q};
        }
        require(bool(input));
        compare(f, iq, tone);
    }
    std::cout << cases << " original-source fits match using Ceres " << CERES_VERSION_STRING
              << '\n';
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
