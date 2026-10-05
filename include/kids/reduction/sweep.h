#pragma once

#include "axes.h"
#include <optional>

namespace kids::reduction {

struct AcquisitionIndex {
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
[[nodiscard]] AcquisitionIndex index_sweep(std::span<const double> lo_hz, IndexOptions options = {},
                                           std::span<const SampleRange> explicit_blocks = {});

// Validate column lengths, identities and half-open row/sample partitions.
void validate_index(const AcquisitionIndex &index);

enum class SweepGrouping { frequency, dwell };
struct SweepBin {
    Index block{};
    double lo_hz{};
    std::vector<SampleRange> spans;
    std::vector<Index> probes;
};
struct SweepPlan {
    AcquisitionIndex index;
    std::vector<Index> input_channels;
    std::vector<Index> channels;
    std::vector<Eigen::Index> columns;
    std::vector<SweepBin> bins;
    SweepGrouping grouping{SweepGrouping::frequency};
};

// Frequency grouping sorts unique LO within each selected block. Dwell
// grouping preserves acquisition order. Requested blocks/channels retain
// caller order; neither reduction nor axis projection redetects blocks.
[[nodiscard]] SweepPlan prepare_sweep(const AcquisitionIndex &index,
                                      std::span<const Index> channels,
                                      std::span<const Index> selected_channels = {},
                                      std::span<const Index> selected_blocks = {},
                                      SweepGrouping grouping = SweepGrouping::frequency);

struct ReducedSweep {
    SweepPlan plan;
    Matrix i, q, std_i, std_q, frequency_hz; // (bin, selected channel)
    Counts finite_i, finite_q;
    std::vector<Index> acquired;
};

// I/Q are (sample, input channel), covering sample_window (default: full index).
// A window must cover every selected bin but need not include an ongoing tail.
// Tone frequencies are baseband Hz, (input block, input channel).
// Population stddev (ddof=0), float64 arithmetic, ordinary nonfinite
// propagation.
[[nodiscard]] ReducedSweep reduce_sweep(Samples i, Samples q, const SweepPlan &plan,
                                        Samples tone_hz, double lo_center_hz,
                                        bool uncertainty = true,
                                        std::optional<SampleRange> sample_window = std::nullopt);

} // namespace kids::reduction
