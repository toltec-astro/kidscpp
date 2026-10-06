#pragma once
#include <array>
#include <kids/model/schema.h>
#include <string_view>

namespace kids::reduce {
// Static dispatch is confined to scientific kernels; storage uses ModelSchema.
template <class Derived> struct ModelBase {
  template <class T>
  static std::array<T, 2> evaluate(double frequency, const T *parameters) {
    return Derived::template response<T>(frequency, parameters);
  }
};
struct S21WithGainLinTrend : ModelBase<S21WithGainLinTrend> {
  enum Parameter {
    fp,
    Qr,
    Qc,
    fr,
    A,
    normI,
    normQ,
    slopeI,
    slopeQ,
    interceptI,
    interceptQ
  };
  static constexpr std::string_view name = "S21WithGainLinTrend";
  static constexpr std::uint32_t version = 1;
  static constexpr std::array parameter_names{
      "fp",    "Qr",     "Qc",     "fr",         "A",         "normI",
      "normQ", "slopeI", "slopeQ", "interceptI", "interceptQ"};
  static constexpr auto parameter_count = parameter_names.size();
  static ModelSchema schema() {
    ModelSchema result{std::string(name), version, {}};
    for (std::string_view p : parameter_names)
      result.parameters.push_back(
          {std::string(p), p == "fp" || p == "fr" ? "Hz" : ""});
    return result;
  }
  template <class T> static std::array<T, 2> response(double f, const T *p) {
    // Preserve v1's physical coordinates and evaluation order.
    const auto x = (f - p[fr]) / p[fr];
    const auto den_i = 2. * p[Qr] * x;
    const auto den2 = 1. + den_i * den_i;
    const auto num_r = p[Qr] / p[Qc], num_i = p[Qr] / p[Qc] * p[A];
    const auto re = (num_r + num_i * den_i) / den2;
    const auto im = (num_i - num_r * den_i) / den2;
    std::array<T, 2> y{p[normI] * re - p[normQ] * im,
                       p[normI] * im + p[normQ] * re};
    y[0] += p[slopeI] * (T(f) - p[fp]) + p[interceptI];
    y[1] += p[slopeQ] * (T(f) - p[fp]) + p[interceptQ];
    return y;
  }
};
} // namespace kids::reduce
