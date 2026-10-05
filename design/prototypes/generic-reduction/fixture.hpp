#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <stdexcept>

namespace preparation_prototype {
inline constexpr std::size_t samples = 6;
inline constexpr std::size_t channels = 3;
inline constexpr std::array<std::int32_t, samples * channels> raw{
    100000, -100000, 50000,  // Excluded sample checks absolute span indexing.
    1, 10, -4,
    2, 20, -1,
    3, 30, 2,
    4, 40, 5,
    6, 60, 9,
};
struct Span { std::size_t begin, end; };
inline constexpr std::array<Span, 2> spans{{{1, 4}, {4, 6}}};

inline void check(std::size_t span, std::size_t channel,
                  double mean, double stddev) {
    // Independently calculated population statistics, including a shorter
    // final observed span; these expectations do not call the shared kernel.
    const double means[2][3]{{2, 20, -1}, {5, 50, 7}};
    const double deviations[2][3]{
        {std::sqrt(2.0 / 3.0), std::sqrt(200.0 / 3.0), std::sqrt(6.0)},
        {1, 10, 2},
    };
    if (!std::isfinite(mean) || !std::isfinite(stddev) ||
        std::abs(mean - means[span][channel]) > 1e-12 ||
        std::abs(stddev - deviations[span][channel]) > 1e-12) {
        throw std::runtime_error("independent population-statistics check failed");
    }
}
}  // namespace preparation_prototype
