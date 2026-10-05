#include <kids/reduction/acquisition.h>
#include <cmath>
#include <limits>
#include <unordered_set>

namespace kids::reduction {

AcquisitionStatus inspect_acquisition(const AcquisitionIndex &index, CompletionEvidence evidence,
                                      std::span<const SweepExpectation> expectations) {
    validate_index(index);
    if (!std::isfinite(evidence.sweep_completion_fraction) || evidence.sweep_completion_fraction <= 0 ||
        evidence.sweep_completion_fraction > 1)
        throw Error(ErrorCode::input, "sweep completion fraction must be in (0, 1]");
    if (evidence.completed_through) {
        const auto end = *evidence.completed_through;
        bool boundary = end == index.samples.begin;
        for (Index b = 0; b < index.block_table.size(); ++b)
            boundary |= end == index.block_table.sample_end(b);
        if (!boundary)
            throw Error(ErrorCode::selection, "completion watermark must be an observed block boundary");
    }
    AcquisitionStatus result;
    result.samples = index.samples;
    result.completed_sample_end = index.samples.begin;
    for (Index b = 0; b < index.block_table.size(); ++b) {
        const auto block = index.block_table[b];
        auto source = b + 1 < index.block_table.size() ? CompletionSource::next_block
                                                     : CompletionSource::unconfirmed;
        if ((evidence.completed_through && block.samples.end <= *evidence.completed_through) ||
            evidence.last_block_complete)
            source = CompletionSource::caller;
        result.blocks.push_back({b, index.block_table.data_kind(b), block.samples, source, {}, {}});
    }
    std::unordered_set<Index> seen;
    for (const auto &expected : expectations) {
        if (expected.block < 0 || expected.block >= index.block_table.size() ||
            !seen.insert(expected.block).second || expected.probes <= 0 || expected.samples_per_probe <= 0 ||
            expected.probes > std::numeric_limits<Index>::max() / expected.samples_per_probe)
            throw Error(ErrorCode::input, "invalid or duplicate per-block sweep expectation");
        const auto block = index.block_table[expected.block];
        const auto probes = block.probe_end - block.probe_start;
        result.blocks[expected.block].expected_samples_present =
            probes == expected.probes &&
            (index.probe_axis.n_samples.segment(block.probe_start, probes) >= expected.samples_per_probe).all();
        const auto expected_samples = expected.probes * expected.samples_per_probe;
        const double fraction = static_cast<double>(block.samples.size()) / expected_samples;
        auto &status = result.blocks[expected.block];
        status.sweep_coverage = SweepCoverage{expected_samples, expected.probes, probes,
            (index.probe_axis.n_samples.segment(block.probe_start, probes) < expected.samples_per_probe).count(),
            std::max(Index{0}, expected.probes - probes), fraction, evidence.sweep_completion_fraction,
            fraction >= evidence.sweep_completion_fraction};
        if (evidence.accept_sweep_heuristic && status.sweep_coverage->likely_complete &&
            status.completion == CompletionSource::unconfirmed)
            status.completion = CompletionSource::sample_coverage_heuristic;
    }
    for (const auto &status : result.blocks) {
        const auto block = index.block_table[status.block];
        if (status.complete()) {
            result.last_complete_block = status.block;
            result.last_complete_probe = block.probe_end - 1;
            result.completed_sample_end = block.samples.end;
        } else {
            result.ongoing_block = status.block;
            result.ongoing_probe = block.probe_end - 1;
            if (block.probe_end - 1 > block.probe_start)
                result.last_complete_probe = block.probe_end - 2;
        }
    }
    return result;
}

PacketCheck inspect_packets(const AcquisitionIndex &index, std::span<const std::uint32_t> counters) {
    validate_index(index);
    if (counters.size() != static_cast<std::size_t>(index.samples.size()))
        throw Error(ErrorCode::shape, "packet counters must cover the acquisition index");
    PacketCheck result;
    for (Index p = 0; p < index.probe_axis.size(); ++p) {
        const auto probe = index.probe_axis[p];
        for (auto s = probe.samples.begin + 1; s < probe.samples.end; ++s) {
            const auto previous = counters[s - 1 - index.samples.begin];
            const auto current = counters[s - index.samples.begin];
            const auto delta = static_cast<std::uint32_t>(current - previous);
            if (delta == 1) continue;
            PacketGap gap{s, p, previous, current, 0, PacketGapKind::missing};
            if (delta == 0) {
                gap.kind = PacketGapKind::duplicate;
                ++result.duplicates;
            } else if (delta >= (std::uint32_t{1} << 31)) {
                gap.kind = PacketGapKind::backward; // reorder/reset ambiguity, not billions of lost packets
                ++result.backwards;
            } else {
                gap.missing_packet_ids = delta - 1;
                if (result.missing_packet_ids > std::numeric_limits<std::uint64_t>::max() - gap.missing_packet_ids)
                    throw Error(ErrorCode::input, "packet gap count overflows");
                result.missing_packet_ids += gap.missing_packet_ids;
            }
            result.gaps.push_back(gap);
        }
    }
    return result;
}
} // namespace kids::reduction
