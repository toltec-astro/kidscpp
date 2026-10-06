#include <algorithm>
#include <cmath>
#include <kids/reduce/sweep.h>
#include <limits>
#include <map>
#include <numeric>
#include <unordered_set>
namespace kids::reduce {
namespace {
void prepare_sweep(ReducedSweep &result, const BlockIndex &index,
                   std::span<const Index> channels,
                   std::span<const Index> selected_channels,
                   std::span<const Index> selected_blocks,
                   SweepGrouping grouping) {
  validate_index(index);
  if (grouping != SweepGrouping::frequency &&
      grouping != SweepGrouping::dwell) {
    throw Error(ErrorCode::selection, "unsupported sweep grouping");
  }
  if (index.chan_axis.size()) {
    for (Index b = 0; b < index.block_table.size(); ++b) {
      auto start = index.block_table.chan_start(b),
           end = index.block_table.chan_end(b);
      if (end - start != static_cast<Index>(channels.size())) {
        throw Error(ErrorCode::shape,
                    "input channels disagree with channel-axis length");
      }
      for (Index c = 0; c < end - start; ++c) {
        if (index.chan_axis.chan(start + c) != channels[c]) {
          throw Error(ErrorCode::selection,
                      "input channels disagree with channel axis");
        }
      }
    }
  }
  result.input_channels.assign(channels.begin(), channels.end());
  result.columns = select_channels(channels, selected_channels);
  for (auto col : result.columns) {
    result.channels.push_back(channels[col]);
  }
  result.grouping = grouping;
  std::vector<Index> blocks(selected_blocks.begin(), selected_blocks.end());
  if (blocks.empty()) {
    blocks.resize(index.block_table.size());
    std::iota(blocks.begin(), blocks.end(), Index{0});
  }
  std::unordered_set<Index> seen;
  for (auto b : blocks) {
    if (b < 0 || b >= index.block_table.size() || !seen.insert(b).second) {
      throw Error(ErrorCode::selection,
                  "selected block is missing or duplicated");
    }
    const auto &block = index.block_table[b];
    std::map<double, SweepBin> grouped;
    for (auto p = block.probe_start; p < block.probe_end; ++p) {
      const auto &probe = index.probe_axis[p];
      if (grouping == SweepGrouping::dwell) {
        result.bins.push_back({b, probe.f_lo, {probe.samples}, {p}});
      } else {
        auto [it, inserted] =
            grouped.try_emplace(probe.f_lo, SweepBin{b, probe.f_lo, {}, {}});
        it->second.spans.push_back(probe.samples);
        it->second.probes.push_back(p);
      }
    }
    for (auto &[f, bin] : grouped) {
      result.bins.push_back(std::move(bin));
    }
  }
}

} // namespace

ReducedSweep
SweepReduce::operator()(Samples i, Samples q, BlockIndex index,
                        std::span<const Index> input_channels, Samples tones,
                        double center,
                        std::optional<SampleRange> sample_window) const {
  ReducedSweep result;
  result.index = std::move(index);
  prepare_sweep(result, result.index, input_channels, config_.channels,
                config_.blocks, config_.grouping);
  const bool uncertainty = config_.uncertainty;
  validate_index(result.index);
  const auto window = sample_window.value_or(result.index.samples);
  if (window.begin < result.index.samples.begin ||
      window.end > result.index.samples.end || window.end < window.begin ||
      i.rows() != window.size() ||
      i.cols() != static_cast<Eigen::Index>(result.input_channels.size()) ||
      q.rows() != i.rows() || q.cols() != i.cols() ||
      tones.rows() !=
          static_cast<Eigen::Index>(result.index.block_table.size()) ||
      tones.cols() != i.cols()) {
    throw Error(ErrorCode::shape,
                "sweep I/Q or per-block tone shape does not match the result");
  }
  if (!std::isfinite(center) || !tones.allFinite()) {
    throw Error(ErrorCode::frequency,
                "tone and center frequencies must be finite Hz");
  }
  if (select_channels(result.input_channels, result.channels) !=
          result.columns ||
      result.channels.size() != result.columns.size()) {
    throw Error(ErrorCode::selection,
                "sweep result channel mapping is inconsistent");
  }
  const Eigen::Index rows = result.bins.size(), cols = result.channels.size();
  for (auto *m : {&result.i, &result.q, &result.frequency_hz}) {
    m->resize(rows, cols);
  }
  result.finite_i.resize(rows, cols);
  result.finite_q.resize(rows, cols);
  if (uncertainty) {
    result.std_i.resize(rows, cols);
    result.std_q.resize(rows, cols);
  }
  bool identity = cols == i.cols();
  for (Eigen::Index c = 0; c < cols; ++c) {
    identity = identity && result.columns[c] == c;
  }
  Matrix scratch;
  std::unordered_set<Index> used_probes;
  for (Eigen::Index b = 0; b < rows; ++b) {
    const auto &bin = result.bins[b];
    if (bin.block < 0 || bin.block >= result.index.block_table.size() ||
        bin.spans.empty() || bin.spans.size() != bin.probes.size()) {
      throw Error(ErrorCode::selection, "invalid sweep bin");
    }
    Index count = 0;
    for (std::size_t s = 0; s < bin.spans.size(); ++s) {
      auto p = bin.probes[s];
      if (p < 0 || p >= result.index.probe_axis.size() ||
          !used_probes.insert(p).second) {
        throw Error(ErrorCode::selection,
                    "missing or duplicated probe in sweep result");
      }
      const auto &probe = result.index.probe_axis[p];
      if (probe.samples.begin < window.begin || probe.samples.end > window.end)
        throw Error(ErrorCode::selection,
                    "sample window does not cover selected probes");
      if (probe.block != bin.block || probe.f_lo != bin.lo_hz ||
          probe.samples != bin.spans[s]) {
        throw Error(ErrorCode::selection,
                    "sweep bin disagrees with acquisition index");
      }
      count += probe.samples.size();
    }
    result.acquired.push_back(count);
    auto reduce = [&](Samples data, Matrix &mean_out, Matrix &std_out,
                      Counts &finite_out) {
      auto stats = [&](const auto &samples) {
        mean_out.row(b) = samples.colwise().mean();
        finite_out.row(b) =
            samples.array().isFinite().template cast<Index>().colwise().sum();
        if (uncertainty) {
          std_out.row(b) = (samples.rowwise() - mean_out.row(b))
                               .array()
                               .square()
                               .colwise()
                               .mean()
                               .sqrt();
        }
      };
      if (cols == 0) {
        return;
      }
      if (identity && bin.spans.size() == 1) {
        stats(data.middleRows(bin.spans[0].begin - window.begin, count));
      } else {
        scratch.resize(count, cols);
        Eigen::Index offset = 0;
        for (auto span : bin.spans) {
          for (Eigen::Index c = 0; c < cols; ++c) {
            scratch.col(c).segment(offset, span.size()) =
                data.col(result.columns[c])
                    .segment(span.begin - window.begin, span.size());
          }
          offset += span.size();
        }
        stats(scratch);
      }
    };
    reduce(i, result.i, result.std_i, result.finite_i);
    reduce(q, result.q, result.std_q, result.finite_q);
    for (Eigen::Index c = 0; c < cols; ++c) {
      result.frequency_hz(b, c) =
          (tones(bin.block, result.columns[c]) + center) + (bin.lo_hz - center);
    }
  }
  return result;
}

} // namespace kids::reduce
