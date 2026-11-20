#pragma once

#include <array>
#include <cstdint>
#include <string_view>
#include <utility>

namespace kids::reduce {
/// Row-preserving fit/export flags. Only fit_unusable forbids inversion.
/// Existing v1 numerical bit values remain unchanged; bit 10 is reserved.
enum FitFlag : std::uint32_t {
  fit_good = 0,
  fit_first_pass_better = 1U << 0,
  seed_large_offset = 1U << 1,
  seed_not_converged = 1U << 2,
  seed_out_of_range = 1U << 3,
  seed_qr_out_of_range = 1U << 4,
  fit_large_offset = 1U << 5,
  fit_not_converged = 1U << 6,
  fit_out_of_range = 1U << 7,
  fit_qr_out_of_range = 1U << 8,
  fit_low_gain = 1U << 9,
  fit_insufficient_data = 1U << 11,
  fit_invalid_data = 1U << 12,
  fit_unusable = 1U << 13,
  fit_at_bound = 1U << 14,
  fit_rank_deficient = 1U << 15,
  fit_condition_high = 1U << 16,
  fit_residual_high = 1U << 17,
  fit_initialization_fallback = 1U << 18,
  fit_no_model = 1U << 19,
  fit_selection_required = 1U << 20,
  fit_probe_outside_window = 1U << 21,
  fit_joint_required = 1U << 22,
  fit_nonlinear_unsupported = 1U << 23,
  fit_recovery_unresolved = 1U << 24,
  fit_power_high = 1U << 25,
  fit_power_low = 1U << 26,
  fit_power_reference_unmatched = 1U << 27,
  fit_nonlinear_limit = 1U << 28,
  fit_resonance_outside_window = 1U << 29,
};
inline constexpr std::array<std::pair<std::string_view, std::uint32_t>, 29>
    fit_flag_definitions{{
        {"fit_first_pass_better", fit_first_pass_better},
        {"seed_large_offset", seed_large_offset},
        {"seed_not_converged", seed_not_converged},
        {"seed_out_of_range", seed_out_of_range},
        {"seed_qr_out_of_range", seed_qr_out_of_range},
        {"fit_large_offset", fit_large_offset},
        {"fit_not_converged", fit_not_converged},
        {"fit_out_of_range", fit_out_of_range},
        {"fit_qr_out_of_range", fit_qr_out_of_range},
        {"fit_low_gain", fit_low_gain},
        {"fit_insufficient_data", fit_insufficient_data},
        {"fit_invalid_data", fit_invalid_data},
        {"fit_unusable", fit_unusable},
        {"fit_at_bound", fit_at_bound},
        {"fit_rank_deficient", fit_rank_deficient},
        {"fit_condition_high", fit_condition_high},
        {"fit_residual_high", fit_residual_high},
        {"fit_initialization_fallback", fit_initialization_fallback},
        {"fit_no_model", fit_no_model},
        {"fit_selection_required", fit_selection_required},
        {"fit_probe_outside_window", fit_probe_outside_window},
        {"fit_joint_required", fit_joint_required},
        {"fit_nonlinear_unsupported", fit_nonlinear_unsupported},
        {"fit_recovery_unresolved", fit_recovery_unresolved},
        {"fit_power_high", fit_power_high},
        {"fit_power_low", fit_power_low},
        {"fit_power_reference_unmatched", fit_power_reference_unmatched},
        {"fit_nonlinear_limit", fit_nonlinear_limit},
        {"fit_resonance_outside_window", fit_resonance_outside_window},
    }};
} // namespace kids::reduce
