#pragma once

// Architecture proof only: finite, unmasked samples; pre-sized, nonaliasing
// outputs; the caller validates sample bounds and compatible value shapes.
// No Eigen, Python, scheduler, or I/O dependency.
#include <cmath>
#include <cstddef>
#include <stdexcept>

namespace preparation_prototype {

// Value may be double or an owning array supporting elementwise arithmetic.
// SampleAt may return a scalar or an expression borrowing live input storage.
template <class Value, class SampleAt>
void population_stats(std::size_t begin, std::size_t end,
                      const SampleAt& sample_at, Value& mean, Value& stddev) {
    if (begin >= end) {
        throw std::invalid_argument("population_stats needs a nonempty span");
    }
    mean = 0.0;
    stddev = 0.0;
    const double count = static_cast<double>(end - begin);
    for (auto sample = begin; sample < end; ++sample) {
        mean += sample_at(sample);
    }
    mean /= count;
    for (auto sample = begin; sample < end; ++sample) {
        // Keep the sampled view/expression alive while delta refers to it.
        const auto value = sample_at(sample);
        const auto delta = value - mean;
        stddev += delta * delta;
    }
    // ADL selects a value type's sqrt; std::sqrt handles ordinary scalars.
    using std::sqrt;
    stddev = sqrt(stddev / count);
}

}  // namespace preparation_prototype
