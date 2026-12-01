#pragma once

/** @file
 * @brief Gainlintrend channel fitting, options and diagnostics.
 * @ingroup kids_reduce
 */
/** @addtogroup kids_reduce
 * @{
 */
#include <kids/model/gainlintrend.h>
#include <kids/model/flags.h>
#include <kids/reduce/sweep.h>
#include <kids/reduce/timestream.h>

namespace kids::reduce {
/// Frequency weighting around the fit's window center.
enum class FitWindow { none, boxcar, gaussian, lorentzian };
/// Ceres residual loss applied in addition to frequency/uncertainty weights.
enum class FitLoss { linear, huber, cauchy };
/// Gainlintrend fitting behavior, retaining the established v1 numerical procedure.
/// Uncertainty weighting is optional for fitting; SweepReduce always emits scatter.
struct FitOptions {
  std::string model{S21WithGainLinTrend::name};
  FitWindow window{FitWindow::lorentzian};
  FitLoss loss{FitLoss::cauchy};
  double window_qr{20000}, qr_min{500}, qr_max{50000};
  double loss_scale{2}, large_offset_widths{6}, min_gain{1};
  int max_iterations{50};
  bool use_uncertainty{
      false}; // std/sqrt(received count); otherwise unit weights
};
/// Per-channel seed, optimizer and residual diagnostics, including rejected pairs.
struct FitDiagnostics {
  Index samples{}, rejected_samples{};
  int iterations{}, total_iterations{},
      termination{-1}; // second pass; all passes; Ceres enum (-1: no solve)
  bool usable{}, converged{};
  double initial_cost{}, final_cost{}, rms{}, elapsed_seconds{};
  double seed_fr{}, seed_qr{}, iq_scale{}; // iq_scale is diagnostic only
  double window_center{}, first_pass_cost{};
  std::uint32_t flags{};
};
/// One channel's fitted model, applied/refined frequencies and diagnostic flags.
struct ChannelFit {
  ModelSchema model;
  std::vector<double> parameters; // ordered by model.parameters
  double f_in{}, f_out{};
  FitDiagnostics diagnostics;
};
/// One fitted block, with every selected input channel retained in original order.
struct SweepFitResult {
  Index block{}; ///< Source sweep block, distinct from a future inverse target block.
  ModelParamsTable model_params; ///< Fitted parameter rows and source fit flags.
  std::vector<FitDiagnostics> diagnostics; ///< One diagnostic record per model row.
};

/// Reject unsupported models and invalid weights, limits or optimizer settings.
void validate_fit_options(const FitOptions &options);
/// One received frequency/I/Q pair per probe in any order. Private fitting
/// storage sorts the paired values and uncertainties; input arrays are unchanged.
/// Repeated frequencies stay separate in S21; D21 uses temporary per-frequency
/// mean I/Q. Rejected nonfinite pairs are counted. No nominal-grid reshape.
/// f_in and frequency are Hz. Optional sigma arrays must match the paired data
/// when uncertainty weighting is enabled. Insufficient usable data returns a
/// flagged ChannelFit; inconsistent input shapes raise Error.
[[nodiscard]] ChannelFit fit_channel(std::span<const double> frequency,
                                     std::span<const double> i,
                                     std::span<const double> q, double f_in,
                                     const FitOptions &options = {},
                                     std::span<const double> sigma_i = {},
                                     std::span<const double> sigma_q = {});
} // namespace kids::reduce

/** @} */
