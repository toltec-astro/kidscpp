#include <kids/reduction/sweep.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <unordered_map>
#include <unordered_set>

namespace kids::reduction {

std::vector<Eigen::Index> select_channels(std::span<const Index> available,
                                          std::span<const Index> selected) {
    if (available.size() > static_cast<std::size_t>(std::numeric_limits<Index>::max()) ||
        selected.size() > static_cast<std::size_t>(std::numeric_limits<Index>::max())) {
        throw Error(ErrorCode::shape, "channel count exceeds Eigen index range");
    }
    std::unordered_map<Index, Eigen::Index> columns;
    for (std::size_t n = 0; n < available.size(); ++n) {
        if (available[n] < 0 || !columns.emplace(available[n], n).second) {
            throw Error(ErrorCode::selection, "channel IDs must be unique and nonnegative");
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
                        "selected channel is missing or duplicated: " + std::to_string(id));
        }
        result.push_back(it->second);
    }
    return result;
}

AcquisitionIndex index_sweep(std::span<const double> lo, IndexOptions options,
                             std::span<const SampleRange> explicit_blocks) {
    if (options.sample_origin < 0 ||
        lo.size() >
            static_cast<std::size_t>(std::numeric_limits<Index>::max() - options.sample_origin)) {
        throw Error(ErrorCode::selection, "invalid sample origin or acquisition length");
    }
    AcquisitionIndex result;
    result.samples = {options.sample_origin, options.sample_origin + static_cast<Index>(lo.size())};
    std::vector<SweepBlock> blocks;
    std::vector<Probe> probes;
    if (!std::isfinite(options.f_lo_center)) {
        throw Error(ErrorCode::frequency, "nonfinite LO center");
    }
    for (double f : lo) {
        if (!std::isfinite(f) || f <= 0) {
            throw Error(ErrorCode::frequency, "LO frequencies must be positive finite Hz");
        }
    }
    std::vector<SampleRange> ranges(explicit_blocks.begin(), explicit_blocks.end());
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
        if (range.begin != next || range.end <= range.begin || range.end > result.samples.end) {
            throw Error(ErrorCode::selection, "explicit blocks must partition the acquisition");
        }
        SweepBlock block{range, static_cast<Index>(probes.size()), 0};
        Index step = 0;
        for (auto begin = range.begin; begin < range.end;) {
            auto f = lo[begin - result.samples.begin];
            auto end = begin + 1;
            while (end < range.end && lo[end - result.samples.begin] == f) {
                ++end;
            }
            probes.push_back({static_cast<Index>(blocks.size()), step++, {begin, end}, f});
            begin = end;
        }
        block.probe_end = static_cast<Index>(probes.size());
        blocks.push_back(block);
        next = range.end;
    }
    if (next != result.samples.end) {
        throw Error(ErrorCode::selection, "explicit blocks do not cover the acquisition");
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

void validate_index(const AcquisitionIndex &index) {
    validate_columns(index.block_table);
    validate_columns(index.probe_axis);
    validate_columns(index.chan_axis);
    if (index.samples.begin < 0 || index.samples.end < index.samples.begin) {
        throw Error(ErrorCode::selection, "invalid acquisition bounds");
    }
    if (!index.probe_axis.f_lo.isFinite().all() || !(index.probe_axis.f_lo > 0).all()) {
        throw Error(ErrorCode::frequency, "LO frequencies must be positive finite Hz");
    }
    if (!index.probe_axis.f_sweep.isFinite().all() || !index.chan_axis.f_tone.isFinite().all() ||
        !index.chan_axis.f_chan.isFinite().all()) {
        throw Error(ErrorCode::frequency, "nonfinite axis frequency");
    }
    Index next_chan = 0;
    for (Index b = 0; b < index.block_table.size(); ++b) {
        const auto begin = index.block_table.chan_start(b), end = index.block_table.chan_end(b);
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
            if (index.probe_axis.n_samples(probe) != p.samples.size() || p.block != b ||
                p.step != probe - block.probe_start || p.samples.begin != sample ||
                p.samples.end <= sample || p.samples.end > block.samples.end) {
                throw Error(ErrorCode::selection, "inconsistent probe index");
            }
            if (probe > block.probe_start && p.f_lo == index.probe_axis.f_lo(probe - 1)) {
                throw Error(ErrorCode::selection, "adjacent equal LO runs in a block must form one probe");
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

SweepPlan prepare_sweep(const AcquisitionIndex &index, std::span<const Index> channels,
                        std::span<const Index> selected_channels,
                        std::span<const Index> selected_blocks, SweepGrouping grouping) {
    validate_index(index);
    if (grouping != SweepGrouping::frequency && grouping != SweepGrouping::dwell) {
        throw Error(ErrorCode::selection, "unsupported sweep grouping");
    }
    if (index.chan_axis.size()) {
        for (Index b = 0; b < index.block_table.size(); ++b) {
            auto start = index.block_table.chan_start(b), end = index.block_table.chan_end(b);
            if (end - start != static_cast<Index>(channels.size())) {
                throw Error(ErrorCode::shape, "input channels disagree with channel-axis length");
            }
            for (Index c = 0; c < end - start; ++c) {
                if (index.chan_axis.chan(start + c) != channels[c]) {
                    throw Error(ErrorCode::selection, "input channels disagree with channel axis");
                }
            }
        }
    }
    SweepPlan plan;
    plan.index = index;
    plan.input_channels.assign(channels.begin(), channels.end());
    plan.columns = select_channels(channels, selected_channels);
    for (auto col : plan.columns) {
        plan.channels.push_back(channels[col]);
    }
    plan.grouping = grouping;
    std::vector<Index> blocks(selected_blocks.begin(), selected_blocks.end());
    if (blocks.empty()) {
        blocks.resize(index.block_table.size());
        std::iota(blocks.begin(), blocks.end(), Index{0});
    }
    std::unordered_set<Index> seen;
    for (auto b : blocks) {
        if (b < 0 || b >= index.block_table.size() || !seen.insert(b).second) {
            throw Error(ErrorCode::selection, "selected block is missing or duplicated");
        }
        const auto &block = index.block_table[b];
        std::map<double, SweepBin> grouped;
        for (auto p = block.probe_start; p < block.probe_end; ++p) {
            const auto &probe = index.probe_axis[p];
            if (grouping == SweepGrouping::dwell) {
                plan.bins.push_back({b, probe.f_lo, {probe.samples}, {p}});
            } else {
                auto [it, inserted] =
                    grouped.try_emplace(probe.f_lo, SweepBin{b, probe.f_lo, {}, {}});
                it->second.spans.push_back(probe.samples);
                it->second.probes.push_back(p);
            }
        }
        for (auto &[f, bin] : grouped) {
            plan.bins.push_back(std::move(bin));
        }
    }
    return plan;
}

ReducedSweep reduce_sweep(Samples i, Samples q, const SweepPlan &plan, Samples tones, double center,
                           bool uncertainty, std::optional<SampleRange> sample_window) {
    validate_index(plan.index);
    const auto window = sample_window.value_or(plan.index.samples);
    if (window.begin < plan.index.samples.begin || window.end > plan.index.samples.end ||
        window.end < window.begin || i.rows() != window.size() ||
        i.cols() != static_cast<Eigen::Index>(plan.input_channels.size()) || q.rows() != i.rows() ||
        q.cols() != i.cols() ||
        tones.rows() != static_cast<Eigen::Index>(plan.index.block_table.size()) ||
        tones.cols() != i.cols()) {
        throw Error(ErrorCode::shape, "sweep I/Q or per-block tone shape does not match the plan");
    }
    if (!std::isfinite(center) || !tones.allFinite()) {
        throw Error(ErrorCode::frequency, "tone and center frequencies must be finite Hz");
    }
    if (select_channels(plan.input_channels, plan.channels) != plan.columns ||
        plan.channels.size() != plan.columns.size()) {
        throw Error(ErrorCode::selection, "sweep plan channel mapping is inconsistent");
    }
    const Eigen::Index rows = plan.bins.size(), cols = plan.channels.size();
    ReducedSweep result;
    result.plan = plan;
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
        identity = identity && plan.columns[c] == c;
    }
    Matrix scratch;
    std::unordered_set<Index> used_probes;
    for (Eigen::Index b = 0; b < rows; ++b) {
        const auto &bin = plan.bins[b];
        if (bin.block < 0 || bin.block >= plan.index.block_table.size() || bin.spans.empty() ||
            bin.spans.size() != bin.probes.size()) {
            throw Error(ErrorCode::selection, "invalid sweep bin");
        }
        Index count = 0;
        for (std::size_t s = 0; s < bin.spans.size(); ++s) {
            auto p = bin.probes[s];
            if (p < 0 || p >= plan.index.probe_axis.size() || !used_probes.insert(p).second) {
                throw Error(ErrorCode::selection, "missing or duplicated probe in sweep plan");
            }
            const auto &probe = plan.index.probe_axis[p];
            if (probe.samples.begin < window.begin || probe.samples.end > window.end)
                throw Error(ErrorCode::selection, "sample window does not cover selected probes");
            if (probe.block != bin.block || probe.f_lo != bin.lo_hz ||
                probe.samples != bin.spans[s]) {
                throw Error(ErrorCode::selection, "sweep bin disagrees with acquisition index");
            }
            count += probe.samples.size();
        }
        result.acquired.push_back(count);
        auto reduce = [&](Samples data, Matrix &mean_out, Matrix &std_out, Counts &finite_out) {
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
                            data.col(plan.columns[c])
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
                (tones(bin.block, plan.columns[c]) + center) + (bin.lo_hz - center);
        }
    }
    return result;
}

} // namespace kids::reduction
