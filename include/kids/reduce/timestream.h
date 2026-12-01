#pragma once

/** @file
 * @brief Prepared timestream inverse and allocation-controlled array operations.
 * @ingroup kids_reduce
 */
/** @addtogroup kids_reduce
 * @{
 */

#include <array>
#include <kids/data/model_params.h>
#include <kids/data/types.h>
#include <kids/data/views.h>
#include <kids/model/schema.h>
#include <optional>
#include <stdexcept>
#include <map>
#include <string>

namespace kids::reduce {

/// Per-channel solving validity; distinct from opaque source fitting flags.
enum ModelFlag : std::uint8_t {
  model_good = 0, ///< No model validity issue.
  nonphysical_model = 1, ///< Physical checks fail; a computable inverse may remain valid.
  unusable_model = 2 ///< Inverse cannot be evaluated; preserve channel with flagged NaNs.
};

struct TimeStreamSolverResult;
struct SolveWorkspace;

/// Align by identity, never by coincidental row count. Every requested channel
/// must have exactly one model row. Bad model rows are retained and flagged;
/// identity/schema errors remain fatal. Extra unselected rows are allowed.
class TimeStreamSolver {
public:
  /// Align once by channel identity and compile model coefficients for reuse.
  explicit TimeStreamSolver(const ModelParamsTable &,
                            std::span<const Index> channels);
  /// Allocate and solve resident arrays in prepared channel order.
  /// No block association is checked at this lower level; use TimestreamReduce
  /// when passing identified block data. normalization is an I/Q divisor.
  [[nodiscard]] TimeStreamSolverResult
  operator()(TimestreamView input, double normalization = 1.) const;
  /// Retained model rows in prepared channel order, including block association.
  [[nodiscard]] const ModelParamsTable &model_params() const noexcept {
    return model_params_;
  }
  /// Prepared rows mi, mq, gainI, gainQ, norm2, Qc, A; columns are selected channels.
  [[nodiscard]] const Matrix &coefficients() const noexcept {
    return coefficients_;
  }
  /// Fixed drive coefficient per channel; zero for version 1 and legacy models.
  [[nodiscard]] const Eigen::VectorXd &b() const noexcept { return b_; }
  /// ModelFlag bits per prepared channel.
  [[nodiscard]] const auto &flags() const noexcept { return flags_; }
  /// Number of prepared channels.
  [[nodiscard]] Eigen::Index channels() const noexcept {
    return coefficients_.cols();
  }

private:
  ModelParamsTable model_params_;
  Eigen::VectorXd b_;
  Matrix coefficients_; // mi, mq, gainI, gainQ, norm2, Qc, A by channel
  Eigen::Array<std::uint8_t, Eigen::Dynamic, 1> flags_;
};

/// I/Q divisor data_accumlen / model_params_accumlen; both must be positive finite.
[[nodiscard]] double iq_normalization(double data_accumlen,
                                      double model_params_accumlen);

/// Per-sample/channel numerical flags. condition_high is a warning with finite
/// output permitted; other nonzero bits indicate failed recovery. Zero does not
/// establish scientific calibration acceptance.
enum SampleFlag : std::uint16_t {
  valid = 0,
  nonfinite_input = 1,
  singular_response = 2,
  nonfinite_output = 4,
  invalid_model = 8,
  recovery_failed = 16, ///< Joint iteration did not converge in its physical domain.
  condition_high = 32, ///< Full-rank response exceeds the configured condition limit.
  residual_high = 64,
  ambiguous_solution = 128,
  iteration_limit = 512,
  stalled = 1024,
  outside_domain = 256, ///< Physical bounds or allowed sweep/continuity displacement exceeded.
  unstable_response = 2048 ///< Fixed-b stationary derivative is nonpositive.
};

/// Physical acceptance rejects finite domain/stability violations. Numerical
/// acceptance retains those values and diagnostics; hard failures always reject.
enum class SampleAcceptance { physical, numerical };
inline std::uint16_t sample_exclusion_mask(SampleAcceptance acceptance) {
    const auto warnings=condition_high | (acceptance==SampleAcceptance::numerical
        ? outside_domain | unstable_response : 0);
    return static_cast<std::uint16_t>(~warnings);
}
inline SampleAcceptance parse_sample_acceptance(const std::string &name) {
    if(name=="physical") return SampleAcceptance::physical;
    if(name=="numerical") return SampleAcceptance::numerical;
    throw std::invalid_argument("sample_acceptance must be physical or numerical");
}

/// Reusable scratch matrices; use a separate workspace for each concurrent call.
struct SolveWorkspace {
  Matrix di, dq, u, v, denominator;
  /// Prepare scratch dimensions; reusing equal dimensions avoids new allocation.
  void resize(Eigen::Index samples, Eigen::Index channels);
};
/// Detached accepted state for ordered chunks from one calibration and stream.
/// Empty state re-anchors to the sweep. Never reuse across different calibrations.
struct JointSolveCheckpoint {
  Eigen::VectorXd state;
};

/// Labeled group output. x columns are channel-major, then resonator.
/// Diagnostics use dr/r_ref and dfr/(2*r_ref*fr_ref), alternating by resonator.
struct JointTimeStreamResult {
  JointCalibration calibration;
  Matrix r, fr, x, covariance;
  Eigen::VectorXd residual_norm, sample_condition, singular_values, noise_amplification;
  Eigen::VectorXi sample_rank;
  Eigen::Array<std::uint16_t, Eigen::Dynamic, 1> flags;
  Index rank{};
  double condition{};
  double state_step_max{.25};
  std::uint8_t calibration_flags{};
};

/// Execute all selected groups using exact channel identities and fixed weights.
/// Partial channel selections retain every resonator and expose rank failure.
[[nodiscard]] std::vector<JointTimeStreamResult> solve_joint_timestream(
    Samples i, Samples q, const TimeStreamSolver &, double normalization = 1.,
    std::map<std::string, JointSolveCheckpoint> *checkpoints = nullptr,
    const std::vector<bool> &reset = {}, double state_step_max = .25,
    std::span<const std::string> requested_groups = {});

/// Owned (sample, channel) frequency-shift/loss outputs and SampleFlag bits.
struct TimeStreamSolverResult {
  Matrix x, r; ///< Solved fractional frequency shift and resonator loss coordinates.
  Mask flags; ///< Per-sample/channel SampleFlag bitmask.
  std::vector<JointTimeStreamResult> joint; ///< Separate, explicitly labeled detector states.
};

/// Inputs are in prepared channel order. Output and workspace must not alias
/// inputs or one another. Shape is checked at entry; workspace can be reused.
/// Invalid responses produce NaN in both outputs and explicit flag bits.
void solve_into(Samples i, Samples q, const TimeStreamSolver &model_params,
                double normalization, Output x, Output r,
                Eigen::Ref<Mask> flags, SolveWorkspace &workspace,
                SampleAcceptance acceptance = SampleAcceptance::physical);
/// Allocating convenience wrapper around solve_into(), in prepared channel order.
[[nodiscard]] TimeStreamSolverResult
solve_timestream(Samples i, Samples q, const TimeStreamSolver &model_params,
                 double normalization = 1.0);

} // namespace kids::reduce

/** @} */
