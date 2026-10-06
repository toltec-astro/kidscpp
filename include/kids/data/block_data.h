#pragma once

#include <kids/data/acquisition.h>
#include <kids/data/views.h>
#include <optional>

namespace kids::reduce {

// The numerical interface borrows identified coordinates and sample storage.
// Owners and storage addresses must remain valid for the view's lifetime.
// Do not mutate inputs during a call.
struct BlockView {
  const BlockIndex &index;
  std::span<const Index> blocks, channels;
  SampleRange samples;
  Samples i, q;
  std::optional<Samples> time;
};

// Raw received samples bound to an identified block selection. The acquisition
// tables keep their original coordinates and order; channels names the I/Q
// columns. Selecting data never changes the source tables. All storage is
// owned.
struct BlockData {
  BlockIndex index;
  std::vector<Index> blocks, channels;
  SampleRange samples;
  Matrix i, q, time;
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

// Empty selects all acquired blocks. Explicit selections follow acquisition
// order and cannot contain missing or repeated blocks.
[[nodiscard]] std::vector<Index>
select_blocks(const BlockIndex &index, std::span<const Index> blocks = {});
[[nodiscard]] SampleRange block_sample_range(const BlockIndex &index,
                                             std::span<const Index> blocks);
void validate_block_data(BlockView data);
inline void validate_block_data(const BlockData &data) {
  validate_block_data(data.view());
}

} // namespace kids::reduce
