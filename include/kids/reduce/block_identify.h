#pragma once

/** @file
 * @brief Identify acquired blocks and their authoritative axes/status.
 * @ingroup kids_reduce
 */
/** @addtogroup kids_reduce
 * @{
 */
#include <kids/io/toltec.h>

namespace kids::reduce {
/// Policy record for BlockIdentify, shared with the acquisition's direct method.
using BlockIdentifyConfig = io::AcquisitionOptions;
/// Identify authoritative block/probe/channel axes and status without reading I/Q.
/// Opening or inspecting a reader does not implicitly run this step. The returned
/// io::Blocks retains the source and immutable index. Re-run after refresh().
class BlockIdentify {
public:
  /// Store boundary, tone-header and completion policy; no data is read yet.
  explicit BlockIdentify(BlockIdentifyConfig config = {})
      : config_(std::move(config)) {}
  /// Identify the acquisition's currently observed extent and bind the result.
  [[nodiscard]] io::Blocks
  operator()(const io::ToltecAcquisition &input) const {
    return input.identify_blocks(config_);
  }

private:
  BlockIdentifyConfig config_;
};

} // namespace kids::reduce

/** @} */
