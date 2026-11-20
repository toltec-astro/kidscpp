#pragma once

#include <array>
#include <cmath>
#include <kids/model/schema.h>
#include <string_view>

namespace kids::reduce {
/// Physical H(f) * [1 - c/(r + i*(f/fr-1))]. Gain is independent of detector
/// state. Version 2 adds fixed b = 2*a_nl*r_calibration^3 for intrinsic detuning recovery.
struct KidsSweepWithAffineGain {
  enum Parameter { f_g, fr, r, c_re, c_im, H0_re, H0_im, H1_re, H1_im, b };
  static constexpr std::string_view name = "KidsSweepWithAffineGain";
  static constexpr std::uint32_t version = 1;
  static ModelSchema schema(std::uint32_t schema_version = version) {
    ModelSchema result = {std::string(name),
            version,
            {{"f_g", "Hz"},
             {"fr", "Hz"},
             {"r", ""},
             {"c_re", ""},
             {"c_im", ""},
             {"H0_re", ""},
             {"H0_im", ""},
             {"H1_re", "1 / Hz"},
             {"H1_im", "1 / Hz"}}};
    if (schema_version == 2) { result.version = 2; result.parameters.push_back({"b", ""}); }
    return result;
  }
};

/// H(f) = H0 * exp[(a - 2*pi*i*tau)*(f-f_g)].
struct KidsSweepWithDelayGain {
  enum Parameter { f_g, fr, r, c_re, c_im, H0_re, H0_im, a, tau, b };
  static constexpr std::string_view name = "KidsSweepWithDelayGain";
  static constexpr std::uint32_t version = 1;
  static ModelSchema schema(std::uint32_t schema_version = version) {
    ModelSchema result = {std::string(name),
            version,
            {{"f_g", "Hz"},
             {"fr", "Hz"},
             {"r", ""},
             {"c_re", ""},
             {"c_im", ""},
             {"H0_re", ""},
             {"H0_im", ""},
             {"a", "1 / Hz"},
             {"tau", "s"}}};
    if (schema_version == 2) { result.version = 2; result.parameters.push_back({"b", ""}); }
    return result;
  }
};
} // namespace kids::reduce
