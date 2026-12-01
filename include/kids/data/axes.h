#pragma once

/** @file
 * @brief Columnar block, probe and channel tables shared with the Python schema.
 * @ingroup kids_data
 */
/** @addtogroup kids_data
 * @{
 */

#include <kids/data/types.h>

namespace kids::reduce {

using IndexColumn = Eigen::Array<Index, Eigen::Dynamic, 1>; ///< Contiguous index column.
using BoolColumn = Eigen::Array<bool, Eigen::Dynamic, 1>; ///< Contiguous boolean column.

/// Column names, row dimensions and units follow ToltecBlocksSchema and
/// ToltecAxisSchema. Each column owns a contiguous Eigen array. Row accessors
/// return values, never references into a second, potentially stale row store.
struct Probe {
  Index block{}, step{}; ///< Acquired block ID and dwell ordinal within that block.
  SampleRange samples; ///< Received dwell samples in original coordinates.
  double f_lo{}; ///< Measured LO frequency, Hz.
};
/// One block-table row value; has no file ownership or read operations.
/// Use kids::io::Block for a bound file selection.
struct Block {
  SampleRange samples; ///< Acquired received-row extent.
  Index probe_start{}, probe_end{}; ///< Half-open probe-axis row interval.
  Index id{}, data_kind{}, chan_start{}, chan_end{}; ///< Identity, kind and channel-axis interval.
};

/// Columnar acquired-block table; intervals reference original sample/axis rows.
/// Each column owns storage. Validate caller-constructed tables before indexing.
struct BlockIndexTable {
  static constexpr const char *dimension = "block";
  IndexColumn block, data_kind, sample_start, sample_end;
  IndexColumn chan_start, chan_end, probe_start, probe_end;
  /// Allocate n rows; callers populate coordinates and identities before use.
  explicit BlockIndexTable(Index n = 0)
      : block(n), data_kind(IndexColumn::Zero(n)), sample_start(n),
        sample_end(n), chan_start(IndexColumn::Zero(n)),
        chan_end(IndexColumn::Zero(n)), probe_start(n), probe_end(n) {}
  [[nodiscard]] Index size() const { return block.size(); }
  [[nodiscard]] bool empty() const { return size() == 0; }
  /// Return one row by value; row must be within [0, size()).
  [[nodiscard]] Block operator[](Index row) const {
    return {{sample_start(row), sample_end(row)},
            probe_start(row),
            probe_end(row),
            block(row),
            data_kind(row),
            chan_start(row),
            chan_end(row)};
  }
  /// Visit each column as f(name, Eigen array, unit), in serialization order.
  template <class F> void columns(F &&f) const {
    f("data_kind", data_kind, "");
    f("sample_start", sample_start, "");
    f("sample_end", sample_end, "");
    f("chan_start", chan_start, "");
    f("chan_end", chan_end, "");
    f("probe_start", probe_start, "");
    f("probe_end", probe_end, "");
    f("block", block, ""); // Python materializes the dimension coordinate last.
  }
};

/// Original ordered LO dwells, including repeated/revisited frequencies.
/// f_lo is absolute Hz; f_sweep is f_lo minus the acquisition LO center.
/// n_samples counts received rows, not nominal packet positions.
struct ProbeAxisTable {
  static constexpr const char *dimension = "probe";
  IndexColumn block, step, n_samples, sample_start, sample_end;
  Eigen::ArrayXd f_lo, f_sweep;
  explicit ProbeAxisTable(Index n = 0)
      : block(n), step(n), n_samples(n), sample_start(n), sample_end(n),
        f_lo(n), f_sweep(n) {}
  [[nodiscard]] Index size() const { return block.size(); }
  /// Return one row by value; row must be within [0, size()).
  [[nodiscard]] Probe operator[](Index row) const {
    return {
        block(row), step(row), {sample_start(row), sample_end(row)}, f_lo(row)};
  }
  /// Visit each column as f(name, Eigen array, unit), in serialization order.
  template <class F> void columns(F &&f) const {
    f("block", block, "");
    f("step", step, "");
    f("f_lo", f_lo, "Hz");
    f("f_sweep", f_sweep, "Hz");
    f("n_samples", n_samples, "");
    f("sample_start", sample_start, "");
    f("sample_end", sample_end, "");
  }
};

/// Per-block channel rows in original tone order; chan IDs can recur by block.
/// f_tone is the tone offset, f_chan = f_tone + LO center, both in Hz.
/// tone_phase uses radians; missing optional tone fields are reported by the reader.
struct ChanAxisTable {
  static constexpr const char *dimension = "chan_entry";
  IndexColumn block, chan;
  Eigen::ArrayXd f_tone, f_chan, tone_amp, tone_phase;
  BoolColumn tone_mask;
  explicit ChanAxisTable(Index n = 0)
      : block(n), chan(n), f_tone(n), f_chan(n), tone_amp(n), tone_phase(n),
        tone_mask(n) {}
  [[nodiscard]] Index size() const { return block.size(); }
  /// Visit each column as f(name, Eigen array, unit), in serialization order.
  template <class F> void columns(F &&f) const {
    f("block", block, "");
    f("chan", chan, "");
    f("f_tone", f_tone, "Hz");
    f("f_chan", f_chan, "Hz");
    f("tone_mask", tone_mask, "");
    f("tone_amp", tone_amp, "");
    f("tone_phase", tone_phase, "rad");
  }
};

/// Validate before accessing user-constructed tables. No type-erased cell store
/// or numeric-to-string conversion is involved in computation.
template <class Table> void validate_columns(const Table &table) {
  table.columns([&](const char *name, const auto &column, const char *) {
    if (column.size() != table.size()) {
      throw Error(ErrorCode::shape,
                  std::string("inconsistent axis column: ") + name);
    }
  });
}

} // namespace kids::reduce

/** @} */
