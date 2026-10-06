#include <kids/reduction/fit.h>
#include <complex>
#include <vector>
int main() {
    std::vector<double> f, i, q;
    for (int k = -40; k <= 40; ++k) {
        f.push_back(500e6 + 2000 * k);
        auto y = std::complex<double>(3e6, 1e6) /
                 std::complex<double>(1, 2 * 15000 * (f.back() - 500001000) / 500001000.);
        y += std::complex<double>(3e7, 2e7) + (f.back() - 500e6) * std::complex<double>(12, -18);
        i.push_back(y.real());
        q.push_back(y.imag());
    }
    kids::reduction::FitOptions options;
    auto result = kids::reduction::fit_channel(f, i, q, 500e6, options);
    return result.diagnostics.converged && std::abs(result.f_out - 500001000) < 1 ? 0 : 1;
}
