#include "core.hpp"
#include "fixture.hpp"
#include <Eigen/Core>
#include <iostream>

int main() {
    using namespace preparation_prototype;
    using Input = Eigen::Matrix<std::int32_t, Eigen::Dynamic, Eigen::Dynamic,
                                Eigen::RowMajor>;
    using Row = Eigen::Array<double, 1, Eigen::Dynamic>;
    const Eigen::Map<const Input> input(raw.data(), samples, channels);
    Row mean(channels), stddev(channels);
    const auto sample_at = [&input](std::size_t sample) {
        // The adapter handles layout and promotion; the core sees only a
        // value-like expression. No whole-input double conversion is needed.
        return input.row(static_cast<Eigen::Index>(sample)).array().cast<double>();
    };
    for (std::size_t span = 0; span < spans.size(); ++span) {
        population_stats(spans[span].begin, spans[span].end,
                         sample_at, mean, stddev);
        for (std::size_t channel = 0; channel < channels; ++channel) {
            check(span, channel, mean(channel), stddev(channel));
        }
    }
    std::cout << "Eigen array instantiation: independent checks passed\n";
}
