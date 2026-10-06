#pragma once

#include <kids/data/axes.h>
#include <optional>

namespace kids::reduce {

struct BlockIndex {
  SampleRange samples;
  BlockIndexTable block_table;
  ProbeAxisTable probe_axis;
  ChanAxisTable chan_axis;
};
struct IndexOptions {
  bool split_resets{true};
  Index sample_origin{0};
  double f_lo_center{0};
};

// LO is in Hz. Equal adjacent values form a probe; negative jumps optionally
// start a block. Explicit absolute block ranges take precedence over resets
// and must partition the entire input. No detector samples are inspected.
[[nodiscard]] BlockIndex
index_sweep(std::span<const double> lo_hz, IndexOptions options = {},
            std::span<const SampleRange> explicit_blocks = {});

// Validate column lengths, identities and half-open row/sample partitions.
void validate_index(const BlockIndex &index);

// Preserve the distinction between confirmed and heuristically inferred
// completion.
enum class CompletionSource {
  unconfirmed,
  next_block,
  caller,
  sample_coverage_heuristic
};
struct CompletionEvidence {
  // Exclusive sample boundary confirmed by the acquisition controller.
  std::optional<Index> completed_through;
  bool last_block_complete{false};
  bool accept_sweep_heuristic{false};
  double sweep_completion_fraction{0.9};
};
struct SweepExpectation {
  Index block{}, probes{}, samples_per_probe{};
};
struct SweepCoverage {
  Index expected_samples{}, expected_probes{}, observed_probes{},
      short_probes{}, absent_probes{};
  double received_fraction{}, completion_threshold{};
  bool likely_complete{};
};
enum class PacketGapKind { missing, duplicate, backward };
struct PacketGap {
  Index sample{},
      probe{}; // right-hand received sample; left-hand sample is sample - 1
  std::uint32_t previous{}, current{}, missing_packet_ids{};
  PacketGapKind kind{};
};
struct PacketCheck {
  std::uint64_t missing_packet_ids{};
  Index duplicates{}, backwards{};
  std::vector<PacketGap> gaps;
};
struct BlockStatus {
  Index block{}, data_kind{};
  SampleRange samples;
  CompletionSource completion{CompletionSource::unconfirmed};
  std::optional<bool> expected_samples_present;
  std::optional<SweepCoverage> sweep_coverage;
  [[nodiscard]] bool complete() const {
    return completion != CompletionSource::unconfirmed;
  }
};
struct AcquisitionStatus {
  SampleRange samples;
  std::vector<BlockStatus> blocks;
  std::optional<Index> last_complete_block, ongoing_block;
  std::optional<Index> last_complete_probe, ongoing_probe;
  Index completed_sample_end{};
  std::optional<PacketCheck>
      packet_check; // absent if packet counters are unavailable
};

// Tables and their diagnostics from one observed acquisition snapshot.
// Downstream selection, reduction and serialization reuse these rather than
// redetecting blocks.
struct IndexedAcquisition {
  BlockIndex index;
  AcquisitionStatus status;
};

// Any number/type of blocks. A successor closes its predecessor; an unconfirmed
// tail stays open unless confirmed or the caller accepts the coverage
// heuristic. Coverage always reports the heuristic estimate, independently of
// that policy. The caller supplies boundaries for otherwise ambiguous
// same-kind/same-LO blocks through the acquisition index.
[[nodiscard]] AcquisitionStatus
inspect_acquisition(const BlockIndex &index, CompletionEvidence evidence = {},
                    std::span<const SweepExpectation> expectations = {});

// Check uint32 packet IDs only within a probe. Acquisition deliberately stops
// recording between LO dwells, so inter-probe counter gaps are not packet loss.
// No missing records are synthesized, and wraparound is treated modulo 2^32.
[[nodiscard]] PacketCheck
inspect_packets(const BlockIndex &index,
                std::span<const std::uint32_t> counters);

} // namespace kids::reduce
