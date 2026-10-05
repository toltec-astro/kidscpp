// Benchmark-only kernel. Same staged algebra as src/kids/timestream/solver.cpp.
// Inputs and outputs are contiguous, row-major float64 (sample, channel).
// Coefficients are seven rows: mi, mq, gainI, gainQ, norm2, Qc, A.
#include <Eigen/Core>
#include <cstddef>

extern "C" int kidscpp_bench_solve(
    const double* i, const double* q, const double* coefficients,
    double iq_norm, std::ptrdiff_t samples, std::ptrdiff_t channels,
    double* x, double* r) noexcept {
    if (!i || !q || !coefficients || !x || !r || samples <= 0 || channels <= 0
        || iq_norm <= 0) return 1;
    try {
        using Array = Eigen::Array<double, Eigen::Dynamic, Eigen::Dynamic,
                                   Eigen::RowMajor>;
        const Eigen::Map<const Array> is{i, samples, channels}, qs{q, samples, channels};
        const Eigen::Map<const Array> c{coefficients, 7, channels};
        Eigen::Map<Array> xs{x, samples, channels}, rs{r, samples, channels};
        const Array di = (is / iq_norm).rowwise() - c.row(0);
        const Array dq = (qs / iq_norm).rowwise() - c.row(1);
        const Array u = (di.rowwise() * c.row(2) + dq.rowwise() * c.row(3))
                           .rowwise() / c.row(4);
        const Array v = (dq.rowwise() * c.row(2) - di.rowwise() * c.row(3))
                           .rowwise() / c.row(4);
        const Array denom = ((u * u + v * v).rowwise() * c.row(5)) * 2.;
        xs = (u.rowwise() * c.row(6) - v) / denom;
        rs = (v.rowwise() * c.row(6) + u) / denom;
        return 0;
    } catch (...) {
        return 2;
    }
}

extern "C" const char* kidscpp_bench_eigen_version() noexcept {
#define BENCH_STRING_INNER(x) #x
#define BENCH_STRING(x) BENCH_STRING_INNER(x)
    return BENCH_STRING(EIGEN_WORLD_VERSION) "." BENCH_STRING(EIGEN_MAJOR_VERSION)
           "." BENCH_STRING(EIGEN_MINOR_VERSION);
}
