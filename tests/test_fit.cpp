#include <complex>
#include <fstream>
#include <gtest/gtest.h>
#include <kids/reduction/fit.h>
#include <numbers>

namespace kr = kids::reduction;
namespace {
constexpr double fp = 500e6, fr = fp + 4321, qr = 13500;
struct Sweep {
    std::vector<double> f, i, q;
    Sweep(bool gaps = false) {
        for (int n = 0; n < 177; ++n) {
            if (gaps && n % 7 == 0)
                continue;
            double freq = fp + (n - 88) * 1500.;
            // Independent complex arithmetic oracle (not the production model).
            std::complex<double> y = 1. / std::complex<double>(1, 2 * qr * (freq - fr) / fr);
            y *= std::complex<double>(1.2e7, -2.5e7);
            y += std::complex<double>(3e7, 2e7);
            y += (freq - fp) * std::complex<double>(12, -18);
            f.push_back(freq);
            i.push_back(y.real());
            q.push_back(y.imag());
        }
    }
};
kr::FitOptions options() {
    kr::FitOptions o;
    o.min_gain = 0;
    return o;
}
} // namespace
TEST(Fitting, GainLinTrendRecoversIrregularReceivedCoordinates) {
    {
        Sweep data(true);
        auto r = kr::fit_channel(data.f, data.i, data.q, fp, options());
        ASSERT_TRUE(r.diagnostics.usable);
        EXPECT_TRUE(r.diagnostics.converged);
        EXPECT_NEAR(r.parameters[1], qr, .1);
        EXPECT_NEAR(r.parameters[3], fr, 0.1);
        EXPECT_EQ(r.diagnostics.flags, 0u);
        EXPECT_DOUBLE_EQ(r.f_out, r.parameters[3]);
        EXPECT_EQ(r.diagnostics.samples, data.f.size());
        for (std::size_t n = 0; n < data.f.size(); ++n) {
            auto y = kr::S21WithGainLinTrend::evaluate(data.f[n], r.parameters.data());
            const double scale = 1e8;
            EXPECT_NEAR(y[0], data.i[n], scale * 1e-6);
            EXPECT_NEAR(y[1], data.q[n], scale * 1e-6);
        }
    }
}
TEST(Fitting, ForwardModelMatchesComplexDefinitionIncludingAsymmetry) {
    const double f = fp + 21000;
    const std::complex<double> h = (qr / 22000.) * std::complex<double>(1, 0.15) /
                                   std::complex<double>(1, 2 * qr * (f - fr) / fr);
    const std::array<double, kr::S21WithGainLinTrend::parameter_count> gain{fp, qr, 22000, fr, 0.15, 2, 3, 0.0001, -0.0002, 4, 5};
    const auto g = kr::S21WithGainLinTrend::evaluate(f, gain.data());
    const auto expected = std::complex<double>(2, 3) * h + std::complex<double>(4, 5) +
                          (f - fp) * std::complex<double>(.0001, -.0002);
    EXPECT_NEAR(g[0], expected.real(), 1e-12);
    EXPECT_NEAR(g[1], expected.imag(), 1e-12);

}
TEST(Fitting, BadPairsAreFlaggedAndNeverShiftOtherMeasurements) {
    Sweep data;
    data.i[71] = std::numeric_limits<double>::quiet_NaN();
    auto r = kr::fit_channel(data.f, data.i, data.q, fp, options());
    EXPECT_TRUE(r.diagnostics.usable);
    EXPECT_NEAR(r.f_out, fr, 0.1);
    EXPECT_EQ(r.diagnostics.samples, 176);
    EXPECT_EQ(r.diagnostics.rejected_samples, 1);
    EXPECT_EQ(r.diagnostics.flags, kr::fit_invalid_data);
    std::fill(data.i.begin(), data.i.end(), 0);
    std::fill(data.q.begin(), data.q.end(), 0);
    r = kr::fit_channel(data.f, data.i, data.q, fp, options());
    EXPECT_FALSE(r.diagnostics.usable);
    EXPECT_TRUE(r.diagnostics.flags & kr::fit_unusable);
    EXPECT_DOUBLE_EQ(r.f_out, fp);
    EXPECT_TRUE(std::isnan(r.parameters[3]));
    r = kr::fit_channel(std::span(data.f).first(3), std::span(data.i).first(3),
                        std::span(data.q).first(3), fp, options());
    EXPECT_TRUE(r.diagnostics.flags & kr::fit_insufficient_data);
    EXPECT_DOUBLE_EQ(r.f_out, fp);
}
TEST(Fitting, ExplicitUncertaintiesAndStructuralErrors) {
    Sweep data;
    std::vector<double> sigma(data.f.size(), 1000);
    sigma[12] = 0;
    auto o = options();
    o.use_uncertainty = true;
    auto r = kr::fit_channel(data.f, data.i, data.q, fp, o, sigma, sigma);
    EXPECT_EQ(r.diagnostics.rejected_samples, 1);
    EXPECT_NEAR(r.f_out, fr, 0.1);
    EXPECT_THROW((void)kr::fit_channel(data.f, data.i, data.q, fp, o), kr::Error);
    o = options();
    o.qr_min = o.qr_max;
    EXPECT_THROW((void)kr::fit_channel(data.f, data.i, data.q, fp, o), kr::Error);
    data.f[0] = data.f[1];
    EXPECT_THROW((void)kr::fit_channel(data.f, data.i, data.q, fp, options()), kr::Error);
    EXPECT_THROW((void)kr::fit_channel(data.f, std::span(data.i).first(2), data.q, fp, options()),
                 kr::Error);
}
TEST(Fitting, NonconvergenceAloneDoesNotReplaceFittedFrequency) {
    Sweep data;
    for (std::size_t n = 0; n < data.i.size(); ++n)
        data.i[n] += 1e5 * std::sin(n * 0.72);
    auto o = options();
    o.max_iterations = 1;
    auto r = kr::fit_channel(data.f, data.i, data.q, fp, o);
    EXPECT_FALSE(r.diagnostics.converged);
    EXPECT_TRUE(r.diagnostics.flags & kr::fit_not_converged);
    EXPECT_DOUBLE_EQ(r.f_out, r.parameters[3]);
}
TEST(Fitting, CostUsesWholeChannelCauchyAndSeedCenteredWindowInPhysicalUnits) {
    Sweep data;
    for (std::size_t k = 0; k < data.i.size(); ++k) {
        data.i[k] += 4e4 * std::sin(.37 * k);
        data.q[k] += 5e4 * std::cos(.63 * k);
    }
    const auto r = kr::fit_channel(data.f, data.i, data.q, fp, options());
    ASSERT_TRUE(r.diagnostics.usable);
    double squared_norm = 0;
    for (std::size_t k = 0; k < data.f.size(); ++k) {
        const auto y = kr::S21WithGainLinTrend::evaluate(data.f[k], r.parameters.data());
        const double x =
            2 / (r.diagnostics.window_center / 20000) * (data.f[k] - r.diagnostics.window_center);
        squared_norm +=
            (std::pow(y[0] - data.i[k], 2) + std::pow(y[1] - data.q[k], 2)) / (1 + x * x);
    }
    EXPECT_NEAR(r.diagnostics.final_cost, 2 * std::log1p(squared_norm / 4), 1e-10);
}
TEST(Fitting, QualityLimitsFlagRatherThanConstrainOrDiscardFit) {
    Sweep data;
    auto o = options();
    o.qr_max = 10000;
    const auto r = kr::fit_channel(data.f, data.i, data.q, fp, o);
    ASSERT_TRUE(r.diagnostics.usable);
    EXPECT_NEAR(r.parameters[1], qr, .1);
    EXPECT_TRUE(r.diagnostics.flags & kr::fit_qr_out_of_range);
    EXPECT_DOUBLE_EQ(r.f_out, r.parameters[3]);
}
TEST(Fitting, MatchesArchivedV1ReferenceChannels) {
    std::ifstream input(KIDS_FIT_FIXTURE);
    ASSERT_TRUE(input);
    std::size_t cases;
    input >> cases;
    for (std::size_t k = 0; k < cases; ++k) {
        SCOPED_TRACE(k);
        std::size_t n;
        double tone, output;
        unsigned flag;
        std::array<double, kr::S21WithGainLinTrend::parameter_count> parameters;
        input >> n >> tone >> output >> flag;
        for (auto &v : parameters)
            input >> v;
        std::vector<double> f(n), i(n), q(n);
        for (std::size_t j = 0; j < n; ++j)
            input >> f[j] >> i[j] >> q[j];
        ASSERT_TRUE(input);
        const auto r = kr::fit_channel(f, i, q, tone);
        EXPECT_EQ(r.diagnostics.flags, flag);
        EXPECT_NEAR(r.f_out, output, .001);
        // Bad/remote resonances are less numerically stable across Ceres builds.
        // Preserve parameters to relative 2e-6; acquisition frequencies tighter.
        for (std::size_t p = 0; p < parameters.size(); ++p)
            EXPECT_NEAR(r.parameters[p], parameters[p],
                        std::max(1e-7, std::abs(parameters[p]) * 2e-6));
    }
}
TEST(Fitting, DerivativeNoiseDoesNotRedefineTheCommandedTarget) {
    Sweep data(true);
    for (std::size_t k = 0; k < data.i.size(); ++k) {
        const auto spur =
            std::complex<double>(4e6, -2e6) /
            std::complex<double>(1, 2 * 50000 * (data.f[k] - fp - 100000) / (fp + 100000));
        data.i[k] += spur.real() + 3e5 * std::sin(k * 1.83);
        data.q[k] += spur.imag() + 3e5 * std::cos(k * 1.71);
    }
    auto r = kr::fit_channel(data.f, data.i, data.q, fp, options());
    EXPECT_TRUE(r.diagnostics.usable && r.diagnostics.converged);
    EXPECT_NEAR(r.parameters[3], fr, 1000);
    EXPECT_NEAR(r.parameters[1], qr, 1500);
}

TEST(Fitting, RemovedFamiliesAreRejected) {
    Sweep data;
    for (const auto *name : {"gain", "trans", "translintrend", "S21WithGain", "S21WithTrans"}) {
        auto o = options();
        o.model = name;
        EXPECT_THROW((void)kr::fit_channel(data.f, data.i, data.q, fp, o), kr::Error);
    }
}
