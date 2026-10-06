#include <algorithm>
#include <kids/reduce/sweep.h>
#include <numeric>

namespace kids::reduce {

ReducedSweep SweepReduce::operator()(BlockView data) const {
  validate_block_data(data);
  const auto blocks = select_blocks(data.index, data.blocks);
  ReducedSweep result;
  result.index = data.index;
  result.channels.assign(data.channels.begin(), data.channels.end());
  if (!blocks.empty()) {
    const auto first = data.index.block_table[blocks.front()];
    const auto &ids = data.index.chan_axis.chan;
    result.input_channels.assign(ids.data() + first.chan_start,
                                 ids.data() + first.chan_end);
    result.columns = select_channels(result.input_channels, data.channels);
  }
  for (auto b : blocks) {
    const auto block = data.index.block_table[b];
    if (block.data_kind && !(block.data_kind & 7))
      throw Error(ErrorCode::selection, "SweepReduce requires sweep blocks");
    for (auto p = block.probe_start; p < block.probe_end; ++p) {
      const auto probe = data.index.probe_axis[p];
      if (probe.samples.begin < data.samples.begin ||
          probe.samples.end > data.samples.end)
        throw Error(ErrorCode::selection,
                    "sweep data must cover each selected probe completely");
      result.bins.push_back({b, probe.f_lo, {probe.samples}, {p}});
    }
  }
  const Index rows = result.bins.size(), cols = data.channels.size();
  for (auto *m : {&result.i, &result.q, &result.std_i, &result.std_q,
                  &result.frequency_hz})
    m->resize(rows, cols);
  result.finite_i.resize(rows, cols);
  result.finite_q.resize(rows, cols);
  result.acquired.reserve(rows);
  Index row = 0;
  for (auto b : blocks) {
    const auto block = data.index.block_table[b];
    const auto &axis = data.index.chan_axis;
    const auto columns = select_channels(
        {axis.chan.data() + block.chan_start,
         static_cast<std::size_t>(block.chan_end - block.chan_start)},
        data.channels);
    for (auto p = block.probe_start; p < block.probe_end; ++p, ++row) {
      const auto probe = data.index.probe_axis[p];
      const auto count = probe.samples.size();
      result.acquired.push_back(count);
      auto reduce = [&](Samples values, Matrix &mean, Matrix &scatter,
                        Counts &finite) {
        if (!cols)
          return;
        const auto samples =
            values.middleRows(probe.samples.begin - data.samples.begin, count);
        mean.row(row) = samples.colwise().mean();
        finite.row(row) =
            samples.array().isFinite().cast<Index>().colwise().sum();
        scatter.row(row) = (samples.rowwise() - mean.row(row))
                               .array()
                               .square()
                               .colwise()
                               .mean()
                               .sqrt();
      };
      reduce(data.i, result.i, result.std_i, result.finite_i);
      reduce(data.q, result.q, result.std_q, result.finite_q);
      for (Index c = 0; c < cols; ++c) {
        const auto frequency = axis.f_chan(block.chan_start + columns[c]) +
                               data.index.probe_axis.f_sweep(p);
        if (!std::isfinite(frequency))
          throw Error(ErrorCode::frequency,
                      "probe and channel frequencies must be finite Hz");
        result.frequency_hz(row, c) = frequency;
      }
    }
  }
  return result;
}
} // namespace kids::reduce
