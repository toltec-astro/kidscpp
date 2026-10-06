#include <algorithm>
#include <cmath>
#include <kids/data/block_data.h>
#include <limits>
#include <map>
#include <numeric>
#include <unordered_map>
#include <unordered_set>

namespace kids::reduce {

AcquisitionStatus
inspect_acquisition(const BlockIndex &index, CompletionEvidence evidence,
                    std::span<const SweepExpectation> expectations) {
  validate_index(index);
  if (!std::isfinite(evidence.sweep_completion_fraction) ||
      evidence.sweep_completion_fraction <= 0 ||
      evidence.sweep_completion_fraction > 1)
    throw Error(ErrorCode::input,
                "sweep completion fraction must be in (0, 1]");
  if (evidence.completed_through) {
    const auto end = *evidence.completed_through;
    bool boundary = end == index.samples.begin;
    for (Index b = 0; b < index.block_table.size(); ++b)
      boundary |= end == index.block_table.sample_end(b);
    if (!boundary)
      throw Error(ErrorCode::selection,
                  "completion watermark must be an observed block boundary");
  }
  AcquisitionStatus result;
  result.samples = index.samples;
  result.completed_sample_end = index.samples.begin;
  for (Index b = 0; b < index.block_table.size(); ++b) {
    const auto block = index.block_table[b];
    auto source = b + 1 < index.block_table.size()
                      ? CompletionSource::next_block
                      : CompletionSource::unconfirmed;
    if ((evidence.completed_through &&
         block.samples.end <= *evidence.completed_through) ||
        evidence.last_block_complete)
      source = CompletionSource::caller;
    result.blocks.push_back(
        {b, index.block_table.data_kind(b), block.samples, source, {}, {}});
  }
  std::unordered_set<Index> seen;
  for (const auto &expected : expectations) {
    if (expected.block < 0 || expected.block >= index.block_table.size() ||
        !seen.insert(expected.block).second || expected.probes <= 0 ||
        expected.samples_per_probe <= 0 ||
        expected.probes >
            std::numeric_limits<Index>::max() / expected.samples_per_probe)
      throw Error(ErrorCode::input,
                  "invalid or duplicate per-block sweep expectation");
    const auto block = index.block_table[expected.block];
    const auto probes = block.probe_end - block.probe_start;
    result.blocks[expected.block].expected_samples_present =
        probes == expected.probes &&
        (index.probe_axis.n_samples.segment(block.probe_start, probes) >=
         expected.samples_per_probe)
            .all();
    const auto expected_samples = expected.probes * expected.samples_per_probe;
    const double fraction =
        static_cast<double>(block.samples.size()) / expected_samples;
    auto &status = result.blocks[expected.block];
    status.sweep_coverage = SweepCoverage{
        expected_samples,
        expected.probes,
        probes,
        (index.probe_axis.n_samples.segment(block.probe_start, probes) <
         expected.samples_per_probe)
            .count(),
        std::max(Index{0}, expected.probes - probes),
        fraction,
        evidence.sweep_completion_fraction,
        fraction >= evidence.sweep_completion_fraction};
    if (evidence.accept_sweep_heuristic &&
        status.sweep_coverage->likely_complete &&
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

PacketCheck inspect_packets(const BlockIndex &index,
                            std::span<const std::uint32_t> counters) {
  validate_index(index);
  if (counters.size() != static_cast<std::size_t>(index.samples.size()))
    throw Error(ErrorCode::shape,
                "packet counters must cover the acquisition index");
  PacketCheck result;
  for (Index p = 0; p < index.probe_axis.size(); ++p) {
    const auto probe = index.probe_axis[p];
    for (auto s = probe.samples.begin + 1; s < probe.samples.end; ++s) {
      const auto previous = counters[s - 1 - index.samples.begin];
      const auto current = counters[s - index.samples.begin];
      const auto delta = static_cast<std::uint32_t>(current - previous);
      if (delta == 1)
        continue;
      PacketGap gap{s, p, previous, current, 0, PacketGapKind::missing};
      if (delta == 0) {
        gap.kind = PacketGapKind::duplicate;
        ++result.duplicates;
      } else if (delta >= (std::uint32_t{1} << 31)) {
        gap.kind = PacketGapKind::backward; // reorder/reset ambiguity, not
                                            // billions of lost packets
        ++result.backwards;
      } else {
        gap.missing_packet_ids = delta - 1;
        if (result.missing_packet_ids >
            std::numeric_limits<std::uint64_t>::max() - gap.missing_packet_ids)
          throw Error(ErrorCode::input, "packet gap count overflows");
        result.missing_packet_ids += gap.missing_packet_ids;
      }
      result.gaps.push_back(gap);
    }
  }
  return result;
}
} // namespace kids::reduce

namespace kids::reduce {

std::vector<Eigen::Index> select_channels(std::span<const Index> available,
                                          std::span<const Index> selected) {
  if (available.size() >
          static_cast<std::size_t>(std::numeric_limits<Index>::max()) ||
      selected.size() >
          static_cast<std::size_t>(std::numeric_limits<Index>::max())) {
    throw Error(ErrorCode::shape, "channel count exceeds Eigen index range");
  }
  std::unordered_map<Index, Eigen::Index> columns;
  for (std::size_t n = 0; n < available.size(); ++n) {
    if (available[n] < 0 || !columns.emplace(available[n], n).second) {
      throw Error(ErrorCode::selection,
                  "channel IDs must be unique and nonnegative");
    }
  }
  std::vector<Eigen::Index> result;
  if (selected.empty()) {
    result.resize(available.size());
    std::iota(result.begin(), result.end(), Eigen::Index{0});
    return result;
  }
  std::unordered_set<Index> seen;
  for (auto id : selected) {
    auto it = columns.find(id);
    if (it == columns.end() || !seen.insert(id).second) {
      throw Error(ErrorCode::selection,
                  "selected channel is missing or duplicated: " +
                      std::to_string(id));
    }
    result.push_back(it->second);
  }
  return result;
}

BlockIndex index_sweep(std::span<const double> lo, IndexOptions options,
                       std::span<const SampleRange> explicit_blocks) {
  if (options.sample_origin < 0 ||
      lo.size() > static_cast<std::size_t>(std::numeric_limits<Index>::max() -
                                           options.sample_origin)) {
    throw Error(ErrorCode::selection,
                "invalid sample origin or acquisition length");
  }
  BlockIndex result;
  result.samples = {options.sample_origin,
                    options.sample_origin + static_cast<Index>(lo.size())};
  std::vector<Block> blocks;
  std::vector<Probe> probes;
  if (!std::isfinite(options.f_lo_center)) {
    throw Error(ErrorCode::frequency, "nonfinite LO center");
  }
  for (double f : lo) {
    if (!std::isfinite(f) || f <= 0) {
      throw Error(ErrorCode::frequency,
                  "LO frequencies must be positive finite Hz");
    }
  }
  std::vector<SampleRange> ranges(explicit_blocks.begin(),
                                  explicit_blocks.end());
  if (ranges.empty() && !lo.empty()) {
    Index start = result.samples.begin;
    for (std::size_t n = 1; n < lo.size(); ++n) {
      if (options.split_resets && lo[n] < lo[n - 1]) {
        auto edge = result.samples.begin + static_cast<Index>(n);
        ranges.push_back({start, edge});
        start = edge;
      }
    }
    ranges.push_back({start, result.samples.end});
  }
  auto next = result.samples.begin;
  for (auto range : ranges) {
    if (range.begin != next || range.end <= range.begin ||
        range.end > result.samples.end) {
      throw Error(ErrorCode::selection,
                  "explicit blocks must partition the acquisition");
    }
    Block block{range, static_cast<Index>(probes.size()), 0};
    Index step = 0;
    for (auto begin = range.begin; begin < range.end;) {
      auto f = lo[begin - result.samples.begin];
      auto end = begin + 1;
      while (end < range.end && lo[end - result.samples.begin] == f) {
        ++end;
      }
      probes.push_back(
          {static_cast<Index>(blocks.size()), step++, {begin, end}, f});
      begin = end;
    }
    block.probe_end = static_cast<Index>(probes.size());
    blocks.push_back(block);
    next = range.end;
  }
  if (next != result.samples.end) {
    throw Error(ErrorCode::selection,
                "explicit blocks do not cover the acquisition");
  }
  result.block_table = BlockIndexTable(blocks.size());
  result.probe_axis = ProbeAxisTable(probes.size());
  for (Index b = 0; b < result.block_table.size(); ++b) {
    result.block_table.block(b) = b;
    result.block_table.sample_start(b) = blocks[b].samples.begin;
    result.block_table.sample_end(b) = blocks[b].samples.end;
    result.block_table.probe_start(b) = blocks[b].probe_start;
    result.block_table.probe_end(b) = blocks[b].probe_end;
  }
  for (Index p = 0; p < result.probe_axis.size(); ++p) {
    result.probe_axis.block(p) = probes[p].block;
    result.probe_axis.step(p) = probes[p].step;
    result.probe_axis.sample_start(p) = probes[p].samples.begin;
    result.probe_axis.sample_end(p) = probes[p].samples.end;
    result.probe_axis.n_samples(p) = probes[p].samples.size();
    result.probe_axis.f_lo(p) = probes[p].f_lo;
  }
  result.probe_axis.f_sweep = result.probe_axis.f_lo - options.f_lo_center;
  return result;
}

void validate_index(const BlockIndex &index) {
  validate_columns(index.block_table);
  validate_columns(index.probe_axis);
  validate_columns(index.chan_axis);
  if (index.samples.begin < 0 || index.samples.end < index.samples.begin) {
    throw Error(ErrorCode::selection, "invalid acquisition bounds");
  }
  if (!index.probe_axis.f_lo.isFinite().all() ||
      !(index.probe_axis.f_lo > 0).all()) {
    throw Error(ErrorCode::frequency,
                "LO frequencies must be positive finite Hz");
  }
  if (!index.probe_axis.f_sweep.isFinite().all() ||
      !index.chan_axis.f_tone.isFinite().all() ||
      !index.chan_axis.f_chan.isFinite().all()) {
    throw Error(ErrorCode::frequency, "nonfinite axis frequency");
  }
  Index next_chan = 0;
  for (Index b = 0; b < index.block_table.size(); ++b) {
    const auto begin = index.block_table.chan_start(b),
               end = index.block_table.chan_end(b);
    if (begin != next_chan || end < begin || end > index.chan_axis.size()) {
      throw Error(ErrorCode::selection, "invalid block channel-axis bounds");
    }
    std::unordered_set<Index> seen;
    for (Index row = begin; row < end; ++row) {
      if (index.chan_axis.block(row) != b || index.chan_axis.chan(row) < 0 ||
          !seen.insert(index.chan_axis.chan(row)).second) {
        throw Error(ErrorCode::selection, "inconsistent channel axis identity");
      }
    }
    next_chan = end;
  }
  if (next_chan != index.chan_axis.size()) {
    throw Error(ErrorCode::selection, "block ranges do not cover channel axis");
  }
  auto sample = index.samples.begin;
  Index probe = 0;
  for (Index b = 0; b < index.block_table.size(); ++b) {
    const auto &block = index.block_table[b];
    if (index.block_table.block(b) != b || block.samples.begin != sample ||
        block.samples.end <= sample || block.samples.end > index.samples.end ||
        block.probe_start != probe || block.probe_end <= probe ||
        block.probe_end > index.probe_axis.size()) {
      throw Error(ErrorCode::selection, "inconsistent sweep block index");
    }
    for (; probe < block.probe_end; ++probe) {
      const auto &p = index.probe_axis[probe];
      if (index.probe_axis.n_samples(probe) != p.samples.size() ||
          p.block != b || p.step != probe - block.probe_start ||
          p.samples.begin != sample || p.samples.end <= sample ||
          p.samples.end > block.samples.end) {
        throw Error(ErrorCode::selection, "inconsistent probe index");
      }
      if (probe > block.probe_start &&
          p.f_lo == index.probe_axis.f_lo(probe - 1)) {
        throw Error(ErrorCode::selection,
                    "adjacent equal LO runs in a block must form one probe");
      }
      sample = p.samples.end;
    }
    if (sample != block.samples.end) {
      throw Error(ErrorCode::selection, "probe spans do not cover the block");
    }
  }
  if (sample != index.samples.end || probe != index.probe_axis.size()) {
    throw Error(ErrorCode::selection, "blocks do not cover the acquisition");
  }
}

} // namespace kids::reduce

namespace kids::reduce {
std::vector<Index> select_blocks(const BlockIndex &index,
                                 std::span<const Index> blocks) {
  validate_index(index);
  std::vector<Index> result(blocks.begin(), blocks.end());
  if (result.empty()) {
    result.resize(index.block_table.size());
    std::iota(result.begin(), result.end(), Index{0});
  }
  Index previous = -1;
  for (auto block : result) {
    if (block <= previous || block >= index.block_table.size())
      throw Error(ErrorCode::selection,
                  "blocks must be unique, present and in acquisition order");
    previous = block;
  }
  return result;
}
SampleRange block_sample_range(const BlockIndex &index,
                               std::span<const Index> blocks) {
  const auto selected = select_blocks(index, blocks);
  if (selected.empty())
    return index.samples;
  return {index.block_table[selected.front()].samples.begin,
          index.block_table[selected.back()].samples.end};
}
void validate_block_data(BlockView data) {
  const auto selected = select_blocks(data.index, data.blocks);
  const auto range = block_sample_range(data.index, selected);
  if (data.samples.begin < range.begin || data.samples.end > range.end ||
      data.samples.end < data.samples.begin ||
      data.i.rows() != data.samples.size() ||
      data.i.cols() != static_cast<Index>(data.channels.size()) ||
      data.q.rows() != data.i.rows() || data.q.cols() != data.i.cols() ||
      (data.time && data.time->size() && data.time->rows() != data.i.rows()))
    throw Error(ErrorCode::shape,
                "block samples, channels and I/Q shapes disagree");
  (void)select_channels(data.channels);
  if (!selected.empty() && data.channels.empty())
    throw Error(ErrorCode::shape,
                "block data requires explicit channel identities");
  for (auto b : selected) {
    const auto block = data.index.block_table[b];
    const auto &axis = data.index.chan_axis;
    if (block.chan_end == block.chan_start)
      throw Error(ErrorCode::shape,
                  "block data requires an identified channel axis");
    std::span<const Index> channels(axis.chan.data() + block.chan_start,
                                    block.chan_end - block.chan_start);
    (void)select_channels(channels, data.channels);
  }
}

} // namespace kids::reduce
