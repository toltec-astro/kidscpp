#include "core.hpp"
#include "fixture.hpp"
#include <iostream>

int main() {
    using namespace preparation_prototype;
    for (std::size_t span = 0; span < spans.size(); ++span) {
        for (std::size_t channel = 0; channel < channels; ++channel) {
            const auto sample_at = [channel](std::size_t sample) {
                return static_cast<double>(raw[sample * channels + channel]);
            };
            double mean, stddev;
            population_stats(spans[span].begin, spans[span].end,
                             sample_at, mean, stddev);
            check(span, channel, mean, stddev);
        }
    }
    bool rejected_empty = false;
    try {
        double mean, stddev;
        population_stats(0, 0, [](std::size_t) { return 0.0; }, mean, stddev);
    } catch (const std::invalid_argument&) {
        rejected_empty = true;
    }
    if (!rejected_empty) throw std::runtime_error("empty span accepted");
    std::cout << "Portable scalar instantiation: independent checks passed\n";
}
