#pragma once

/** @file
 * @brief Sweep means and population scatter in identified probe order.
 * @ingroup kids_reduce
 */
/** @addtogroup kids_reduce
 * @{
 */
#include <kids/data/block_data.h>
#include <kids/data/views.h>

namespace kids::reduce {
/// One output row per identified probe, in probe-axis order. The single-entry
/// spans/probes fields retain the existing serialized membership representation.
struct SweepBin {
  Index block{};
  double lo_hz{};
  std::vector<SampleRange> spans;
  std::vector<Index> probes;
};
/// Owned dwell statistics and paired frequencies, preserving original probe order.
/// I/Q, stddev and frequency have shape (bin, selected channel). Finite counts
/// are diagnostics; means/stddev retain ordinary nonfinite propagation.
struct ReducedSweep {
  BlockIndex index;
  std::vector<Index> input_channels, channels, columns;
  std::vector<SweepBin> bins;
  Matrix i, q, std_i, std_q, frequency_hz; // (bin, selected channel)
  Counts finite_i, finite_q;
  std::vector<Index> acquired;
  /// Borrow paired arrays for scientific code; this result must outlive the view.
  [[nodiscard]] SweepView view() const & { return {i, q, frequency_hz}; }
  SweepView view() const && = delete;
};

/// BlockIdentify's probe intervals and ordering are authoritative. Reduction
/// never merges, splits or sorts probes, including revisited frequencies.
/// Population stddev (ddof=0) is always produced, with float64 arithmetic and
/// ordinary nonfinite propagation. A finite single-sample probe has zero stddev.
class SweepReduce {
public:
  /// Reduce selected complete probe intervals from borrowed data.
  /// Throws Error if the sample window truncates a selected dwell.
  [[nodiscard]] ReducedSweep operator()(BlockView data) const;
  /// Reduce owned raw data through the same borrowed-view implementation.
  [[nodiscard]] ReducedSweep operator()(const BlockData &data) const {
    return (*this)(data.view());
  }
};
} // namespace kids::reduce

/** @} */
