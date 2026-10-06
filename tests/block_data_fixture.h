#pragma once
#include <kids/data/block_data.h>

// Adapt the independent numeric fixture's compact tone matrix to native axes.
inline kids::reduce::BlockData fixture_data(
    kids::reduce::BlockIndex index, kids::reduce::Samples i, kids::reduce::Samples q,
    const std::vector<kids::reduce::Index> &channels, kids::reduce::Samples tones,
    double center, const std::vector<kids::reduce::Index> &selected = {},
    const std::vector<kids::reduce::Index> &blocks = {},
    std::optional<kids::reduce::SampleRange> samples = std::nullopt) {
    namespace kr = kids::reduce;
    const kr::Index nc = channels.size(), nb = index.block_table.size();
    if (tones.rows() != nb || tones.cols() != nc)
        throw kr::Error(kr::ErrorCode::shape, "invalid fixture tones");
    index.chan_axis = kr::ChanAxisTable(nb * nc);
    index.probe_axis.f_sweep = index.probe_axis.f_lo - center;
    for (kr::Index b = 0; b < nb; ++b) {
        index.block_table.chan_start(b) = b * nc;
        index.block_table.chan_end(b) = (b + 1) * nc;
        for (kr::Index c = 0; c < nc; ++c) {
            auto row = b * nc + c;
            index.chan_axis.block(row) = b;
            index.chan_axis.chan(row) = channels[c];
            index.chan_axis.f_tone(row) = tones(b, c);
            index.chan_axis.f_chan(row) = tones(b, c) + center;
            index.chan_axis.tone_mask(row) = true;
            index.chan_axis.tone_amp(row) = 1;
            index.chan_axis.tone_phase(row) = 0;
        }
    }
    const auto cols = kr::select_channels(channels, selected);
    kr::Matrix a(i.rows(), cols.size()), b(q.rows(), cols.size());
    for (std::size_t c = 0; c < cols.size(); ++c) {
        a.col(c) = i.col(cols[c]); b.col(c) = q.col(cols[c]);
    }
    auto selection = kr::select_blocks(index, blocks);
    auto range = samples.value_or(index.samples);
    return {std::move(index), std::move(selection), selected.empty() ? channels : selected,
            range, std::move(a), std::move(b), {}};
}
