#pragma once
#include "model_schema.h"
#include <array>
#include <string_view>

namespace kids::reduction {
// Static dispatch is confined to scientific kernels; storage uses ModelSchema.
template <class Derived> struct ModelBase {
    template <class T> static std::array<T, 2> evaluate(double frequency, const T *parameters) {
        return Derived::template response<T>(frequency, parameters);
    }
};
struct S21WithGainLinTrend : ModelBase<S21WithGainLinTrend> {
    static constexpr std::string_view name = "S21WithGainLinTrend";
    static constexpr std::uint32_t version = 1;
    static constexpr std::array parameter_names{"fp",     "Qr",         "Qc",        "fr",
                                                "A",      "normI",      "normQ",     "slopeI",
                                                "slopeQ", "interceptI", "interceptQ"};
    static constexpr auto parameter_count = parameter_names.size();
    static ModelSchema schema() {
        ModelSchema result{std::string(name), version, {}};
        for (std::string_view p : parameter_names)
            result.parameters.push_back({std::string(p), p == "fp" || p == "fr" ? "Hz" : ""});
        return result;
    }
    template <class T> static std::array<T, 2> response(double f, const T *p) {
        // Preserve v1's physical coordinates and evaluation order.
        const auto x = (f - p[3]) / p[3];
        const auto den_i = 2. * p[1] * x;
        const auto den2 = 1. + den_i * den_i;
        const auto num_r = p[1] / p[2], num_i = p[1] / p[2] * p[4];
        const auto re = (num_r + num_i * den_i) / den2;
        const auto im = (num_i - num_r * den_i) / den2;
        std::array<T, 2> y{p[5] * re - p[6] * im, p[5] * im + p[6] * re};
        y[0] += p[7] * (T(f) - p[0]) + p[9];
        y[1] += p[8] * (T(f) - p[0]) + p[10];
        return y;
    }
};
} // namespace kids::reduction
