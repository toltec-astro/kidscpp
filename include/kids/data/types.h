#pragma once

/** @file
 * @brief Shared Eigen types, sample coordinates and validation errors.
 * @ingroup kids_data
 */
/** @addtogroup kids_data
 * @{
 */

#include <Eigen/Core>
#include <cstdint>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace kids::reduce {

/// Version of the shared numerical behavior contract.
inline constexpr std::string_view contract_version = "kids.reduction/1";
/// Eigen's native signed index type, also used for channel and block identities.
using Eigen::Index;
/// Owned row-major float64 matrix; signal arrays use (sample/probe, channel).
using Matrix =
    Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
/// Owned row-major received/finite sample counts in Eigen::Index.
using Counts =
    Eigen::Matrix<Index, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
/// Owned row-major per-sample/channel flag bits.
using Mask = Eigen::Matrix<std::uint16_t, Eigen::Dynamic, Eigen::Dynamic,
                           Eigen::RowMajor>;
using Samples = Eigen::Ref<const Matrix>; ///< Borrowed read-only signal matrix.
using Output = Eigen::Ref<Matrix>; ///< Borrowed writable output matrix.

/// Validation error category; scientific failures have separate result flags.
enum class ErrorCode {
  shape, ///< Incompatible array or column dimensions.
  selection, ///< Invalid identity, range, ordering or source association.
  frequency, ///< Invalid/missing frequency coordinates.
  model_params, ///< Invalid model schema or parameter representation.
  normalization, ///< Invalid accumulation length or normalization divisor.
  input ///< Invalid source contents or unsupported acquisition encoding.
};

/// Invalid input with a stable machine-readable category and explanatory message.
class Error : public std::invalid_argument {
public:
  Error(ErrorCode code, const std::string &message)
      : std::invalid_argument(message), code_(code) {}
  /// Category for callers that need to handle validation failures selectively.
  [[nodiscard]] ErrorCode code() const noexcept { return code_; }

private:
  ErrorCode code_;
};

/// Half-open received-sample interval in original acquisition coordinates.
struct SampleRange {
  Index begin{}; ///< Inclusive start.
  Index end{}; ///< Exclusive end.
  /// Number of received rows; validation requires end >= begin.
  [[nodiscard]] Index size() const noexcept { return end - begin; }
  bool operator==(const SampleRange &) const = default;
};

/// Returns input column indices in requested identity order. Empty selection
/// means all channels. IDs must be unique and nonnegative, including the
/// request.
[[nodiscard]] std::vector<Eigen::Index>
select_channels(std::span<const Index> available,
                std::span<const Index> selected = {});

} // namespace kids::reduce

/** @} */
