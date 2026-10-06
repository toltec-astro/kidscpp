#pragma once
#include <kids/io/toltec.h>

namespace kids::reduce {
// Explicit processing step over a native acquisition. Opening a reader and
// inspecting its metadata never invokes this step. Re-run after refresh().
using BlockIdentifyConfig = io::AcquisitionOptions;
class BlockIdentify {
public:
  explicit BlockIdentify(BlockIdentifyConfig config = {})
      : config_(std::move(config)) {}
  [[nodiscard]] IndexedAcquisition
  operator()(const io::ToltecReader &input) const {
    return input.inspect(config_);
  }

private:
  BlockIdentifyConfig config_;
};

} // namespace kids::reduce
