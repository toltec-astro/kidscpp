#pragma once
#include <kids/data/block_data.h>
#include <kids/data/views.h>

namespace kids::reduce {
// One output row per identified probe, in probe-axis order. The single-entry
// spans/probes fields retain the existing serialized membership representation.
struct SweepBin {
  Index block{};
  double lo_hz{};
  std::vector<SampleRange> spans;
  std::vector<Index> probes;
};
struct ReducedSweep {
  BlockIndex index;
  std::vector<Index> input_channels, channels, columns;
  std::vector<SweepBin> bins;
  Matrix i, q, std_i, std_q, frequency_hz; // (bin, selected channel)
  Counts finite_i, finite_q;
  std::vector<Index> acquired;
  [[nodiscard]] SweepView view() const & { return {i, q, frequency_hz}; }
  SweepView view() const && = delete;
};

// BlockIdentify's probe intervals and ordering are authoritative. Reduction
// never merges, splits or sorts probes, including revisited frequencies.
// Population stddev (ddof=0) is always produced, with float64 arithmetic and
// ordinary nonfinite propagation. A finite single-sample probe has zero stddev.
class SweepReduce {
public:
  [[nodiscard]] ReducedSweep operator()(BlockView data) const;
  [[nodiscard]] ReducedSweep operator()(const BlockData &data) const {
    return (*this)(data.view());
  }
};
} // namespace kids::reduce
