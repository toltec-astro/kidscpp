#pragma once
#include <kids/data/acquisition.h>
#include <kids/data/views.h>

namespace kids::reduce {
enum class SweepGrouping { frequency, dwell };
struct SweepReduceConfig {
  std::vector<Index>
      channels; // empty selects all input channels; preserves caller order
  std::vector<Index> blocks; // empty selects all explicitly supplied blocks
  SweepGrouping grouping{SweepGrouping::frequency};
  bool uncertainty{true};
};
// A reduced frequency bin records exactly which received probes contributed.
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
  SweepGrouping grouping{SweepGrouping::frequency};
  Matrix i, q, std_i, std_q, frequency_hz; // (bin, selected channel)
  Counts finite_i, finite_q;
  std::vector<Index> acquired;
  [[nodiscard]] SweepView view() const & { return {i, q, frequency_hz}; }
  SweepView view() const && = delete;
};

// Explicit block/axis data is the boundary. Grouping and column maps are built
// inside this operation, never supplied as a mutable execution plan.
// I/Q: (received sample, input channel), tones: (block, input channel), in Hz.
// sample_window is absolute and may exclude an ongoing tail. Population stddev
// (ddof=0), float64 arithmetic and ordinary nonfinite propagation are retained.
class SweepReduce {
public:
  explicit SweepReduce(SweepReduceConfig config = {})
      : config_(std::move(config)) {}
  [[nodiscard]] const SweepReduceConfig &config() const noexcept {
    return config_;
  }
  [[nodiscard]] ReducedSweep
  operator()(Samples i, Samples q, BlockIndex index,
             std::span<const Index> input_channels, Samples tone_hz,
             double lo_center_hz,
             std::optional<SampleRange> sample_window = std::nullopt) const;

private:
  SweepReduceConfig config_;
};
} // namespace kids::reduce
