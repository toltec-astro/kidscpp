#pragma once

/** @file
 * @brief Owned raw block data and borrowed numerical views.
 * @ingroup kids_data
 */
/** @addtogroup kids_data
 * @{
 */

#include <kids/data/acquisition.h>
#include <kids/data/views.h>
#include <optional>

namespace kids::reduce {

/// The numerical interface borrows identified coordinates and sample storage.
/// Owners and storage addresses must remain valid for the view's lifetime.
/// Do not mutate inputs during a call.
struct BlockView {
  const BlockIndex &index; ///< Original identified tables, not trimmed by selection.
  std::span<const Index> blocks, channels; ///< Selected IDs; channels name I/Q columns.
  SampleRange samples; ///< Absolute received-row window covered by I/Q.
  Samples i, q; ///< Borrowed (received sample, selected channel) float64 arrays.
  std::optional<Samples> time; ///< Optional (received sample, time field) array.
};

/// Raw received samples bound to an identified block selection. The acquisition
/// tables keep their original coordinates and order; channels names the I/Q
/// columns. Selecting data never changes the source tables. All storage is
/// owned.
struct BlockData {
  BlockIndex index;
  std::vector<Index> blocks, channels;
  SampleRange samples;
  Matrix i, q, time;
  /// Borrow these arrays and coordinates; this owner must outlive the view.
  [[nodiscard]] BlockView view() const & {
    return {index,
            blocks,
            channels,
            samples,
            i,
            q,
            time.size() ? std::optional<Samples>{time} : std::nullopt};
  }
  BlockView view() const && = delete;
};

/// Empty selects all acquired blocks. Explicit selections follow acquisition
/// order and cannot contain missing or repeated blocks.
[[nodiscard]] std::vector<Index>
select_blocks(const BlockIndex &index, std::span<const Index> blocks = {});
/// Bounding absolute sample interval for a valid acquired-block selection.
[[nodiscard]] SampleRange block_sample_range(const BlockIndex &index,
                                             std::span<const Index> blocks);
/// Check selected IDs, sample bounds, I/Q/time shapes and index consistency.
/// Throws Error on invalid input; does not load, sort or modify data.
void validate_block_data(BlockView data);
/// Validate owned data through its borrowed view.
inline void validate_block_data(const BlockData &data) {
  validate_block_data(data.view());
}

} // namespace kids::reduce

/** @} */
