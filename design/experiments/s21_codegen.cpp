// Code-generation experiment, not a production kernel or a benchmark.
// Requires valid disjoint buffers, contiguous rows, finite coefficients, and
// nonzero denominators whose squares remain representable. No masks or
// extreme-range handling are implemented here. Deliberately no SIMD library,
// Eigen, templates, restrict extension, OpenMP, or fast-math requirement.
#include <cstddef>

struct PreparedS21View {
    const double* offset_i;
    const double* offset_q;
    const double* numerator_i;
    const double* numerator_q;
};

void s21_codegen_probe(std::size_t rows, std::size_t tones,
                       const double* input_i, const double* input_q,
                       double* output_x, double* output_r,
                       PreparedS21View calibration)
{
    for (std::size_t row = 0; row < rows; ++row) {
        const auto start = row * tones;
        for (std::size_t tone = 0; tone < tones; ++tone) {
            const auto index = start + tone;
            const auto di = input_i[index] - calibration.offset_i[tone];
            const auto dq = input_q[index] - calibration.offset_q[tone];
            const auto denominator = di * di + dq * dq;
            const auto ki = calibration.numerator_i[tone];
            const auto kq = calibration.numerator_q[tone];
            output_r[index] = (ki * di + kq * dq) / denominator;
            output_x[index] = (kq * di - ki * dq) / denominator;
        }
    }
}
