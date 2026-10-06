#pragma once
#include <kids/model/gainlintrend.h>
#include <kids/reduce/sweep.h>
#include <kids/reduce/timestream.h>

namespace kids::reduce {
enum class FitWindow { none, boxcar, gaussian, lorentzian };
enum class FitLoss { linear, huber, cauchy };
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
enum FitFlag : std::uint32_t {
  fit_good = 0,
  fit_first_pass_better = 1 << 0,
  seed_large_offset = 1 << 1,
  seed_not_converged = 1 << 2, // retains v1 D21NotConverged bit
  seed_out_of_range = 1 << 3,
  seed_qr_out_of_range = 1 << 4,
  fit_large_offset = 1 << 5,
  fit_not_converged = 1 << 6,
  fit_out_of_range = 1 << 7,
  fit_qr_out_of_range = 1 << 8,
  fit_low_gain = 1 << 9,
  fit_insufficient_data = 1 << 11,
  fit_invalid_data = 1 << 12,
  fit_unusable = 1 << 13
};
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
struct ChannelFit {
  ModelSchema model;
  std::vector<double> parameters; // ordered by model.parameters
  double f_in{}, f_out{};
  FitDiagnostics diagnostics;
};
struct SweepFitResult {
  Index block{};
  ModelParamsTable model_params;
  std::vector<FitDiagnostics> diagnostics;
};

void validate_fit_options(const FitOptions &options);
// One received frequency/I/Q pair per probe in any order. Private fitting
// storage sorts the paired values and uncertainties; input arrays are unchanged.
// Repeated frequencies stay separate in S21; D21 uses temporary per-frequency
// mean I/Q. Rejected nonfinite pairs are counted. No nominal-grid reshape.
[[nodiscard]] ChannelFit fit_channel(std::span<const double> frequency,
                                     std::span<const double> i,
                                     std::span<const double> q, double f_in,
                                     const FitOptions &options = {},
                                     std::span<const double> sigma_i = {},
                                     std::span<const double> sigma_q = {});
} // namespace kids::reduce
