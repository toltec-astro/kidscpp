#pragma once

/** @file
 * @brief File-independent indexing, completion, coverage and packet diagnostics.
 * @ingroup kids_data
 */
/** @addtogroup kids_data
 * @{
 */

#include <kids/data/axes.h>
#include <optional>

namespace kids::reduce {

struct BlockIndex;
/// LO-based boundary rules for received samples.
struct IndexOptions {
  bool split_resets{true}; ///< Start blocks on negative LO jumps unless explicit ranges apply.
  Index sample_origin{0}; ///< Absolute row coordinate of the first supplied LO sample.
  double f_lo_center{0}; ///< Hz subtracted from f_lo to form f_sweep.
};

/// LO is in Hz. Equal adjacent values form a probe; negative jumps optionally
/// start a block. Explicit absolute block ranges take precedence over resets
/// and must partition the entire input. No detector samples are inspected.
[[nodiscard]] BlockIndex
index_sweep(std::span<const double> lo_hz, IndexOptions options = {},
            std::span<const SampleRange> explicit_blocks = {});

/// Validate column lengths, identities and half-open row/sample partitions.
void validate_index(const BlockIndex &index);

/// Preserve the distinction between confirmed and heuristically inferred
/// completion.
enum class CompletionSource {
  unconfirmed, ///< Tail remains ongoing.
  next_block, ///< A succeeding acquired block establishes completion.
  caller, ///< Acquisition controller supplied confirmation.
  sample_coverage_heuristic ///< Caller opted into inferred coverage-based completion.
};
/// Completion evidence and explicit policy for accepting the 90% heuristic.
struct CompletionEvidence {
  /// Exclusive sample boundary confirmed by the acquisition controller.
  std::optional<Index> completed_through;
  bool last_block_complete{false}; ///< Controller confirms the last observed block.
  bool accept_sweep_heuristic{false}; ///< Permit likely_complete to close a sweep tail.
  double sweep_completion_fraction{0.9}; ///< Required received/expected fraction.
};
/// Nominal dwell counts used for diagnostics, never for synthesizing samples.
struct SweepExpectation {
  Index block{}, probes{}, samples_per_probe{};
};
/// Observed versus nominal sweep coverage, independent of completion policy.
struct SweepCoverage {
  Index expected_samples{}, expected_probes{}, observed_probes{},
      short_probes{}, absent_probes{};
  double received_fraction{}, completion_threshold{};
  bool likely_complete{}; ///< Whether received_fraction meets completion_threshold.
};
/// Discontinuity between adjacent received counters within the same dwell.
enum class PacketGapKind { missing, duplicate, backward };
/// One packet-counter discontinuity; sample identifies its right-hand received row.
struct PacketGap {
  Index sample{},
      probe{}; // right-hand received sample; left-hand sample is sample - 1
  std::uint32_t previous{}, current{}, missing_packet_ids{};
  PacketGapKind kind{};
};
/// Aggregate packet diagnostics; pauses between distinct probes are excluded.
struct PacketCheck {
  std::uint64_t missing_packet_ids{};
  Index duplicates{}, backwards{};
  std::vector<PacketGap> gaps;
};
/// Completion/coverage for one acquired block, including an ongoing tail.
struct BlockStatus {
  Index block{}, data_kind{};
  SampleRange samples;
  CompletionSource completion{CompletionSource::unconfirmed};
  std::optional<bool> expected_samples_present;
  std::optional<SweepCoverage> sweep_coverage;
  /// True for confirmed or explicitly accepted inferred completion.
  [[nodiscard]] bool complete() const {
    return completion != CompletionSource::unconfirmed;
  }
};
/// Status over the observed extent; optional selectors are absent when unavailable.
struct AcquisitionStatus {
  SampleRange samples;
  std::vector<BlockStatus> blocks;
  std::optional<Index> last_complete_block, ongoing_block;
  std::optional<Index> last_complete_probe, ongoing_probe;
  Index completed_sample_end{};
  std::optional<PacketCheck>
      packet_check; // absent if packet counters are unavailable
};

/// Identified acquisition tables and their completion/coverage state. No I/Q.
struct BlockIndex {
  SampleRange samples; ///< Full identified received-row extent.
  BlockIndexTable block_table; ///< Acquired block rows, including ongoing blocks.
  ProbeAxisTable probe_axis; ///< Authoritative dwell intervals in original order.
  ChanAxisTable chan_axis; ///< Original per-block tone/channel rows.
  AcquisitionStatus status; ///< Completion, coverage and packet diagnostics.
  /// Process-local acquisition generation; never serialized as scientific data.
  std::uint64_t source_token{};
};

/// Any number/type of blocks. A successor closes its predecessor; an unconfirmed
/// tail stays open unless confirmed or the caller accepts the coverage
/// heuristic. Coverage always reports the heuristic estimate, independently of
/// that policy. The caller supplies boundaries for otherwise ambiguous
/// same-kind/same-LO blocks through the acquisition index.
[[nodiscard]] AcquisitionStatus
inspect_acquisition(const BlockIndex &index, CompletionEvidence evidence = {},
                    std::span<const SweepExpectation> expectations = {});

/// Check uint32 packet IDs only within a probe. Acquisition deliberately stops
/// recording between LO dwells, so inter-probe counter gaps are not packet loss.
/// No missing records are synthesized, and wraparound is treated modulo 2^32.
[[nodiscard]] PacketCheck
inspect_packets(const BlockIndex &index,
                std::span<const std::uint32_t> counters);

} // namespace kids::reduce

/** @} */
