#pragma once

/** @file
 * @brief Bound acquisition/block access and ECSV/NetCDF products.
 * @ingroup kids_io
 */
/** @addtogroup kids_io
 * @{
 */

#include <filesystem>
#include <kids/reduce/sweep.h>
#include <kids/data/block_data.h>
#include <kids/reduce/timestream.h>
#include <kids/reduce/fit.h>
#include <map>
#include <memory>

namespace YAML { class Node; }

namespace kids::io {

/// Explicit application order; defaults never replace present model headers.
enum class StubMode { override, default_ };
struct AcquisitionStub {
    std::filesystem::path filepath;
    StubMode mode{StubMode::override};
};
/// Resolve exact files or {path, name} rules using Tula's {stem} formatter.
/// Entries require mode: override/default. No directory search or file selection.
[[nodiscard]] std::vector<AcquisitionStub> resolve_stubs(
    const YAML::Node &entries, const std::filesystem::path &input,
    const std::filesystem::path &base = {});
/// Resolve whole-variable sources over a read-only acquisition. Only selected
/// replacements/additions are returned; all other variables remain in source.
/// Match fields validate the original base; named dimensions retain their size.
/// Coupled model/coordinate groups are applied atomically. Files must remain
/// unchanged while a consumer reads the returned sources.
[[nodiscard]] std::map<std::string, std::filesystem::path> acquisition_variable_sources(
    const std::filesystem::path &source, const std::vector<AcquisitionStub> &stubs,
    const std::vector<std::string> &required_matches = {});
/// Read a native model slot without detector I/Q. With stubs, validate target
/// identity/settings and apply the model group atomically in explicit order.
[[nodiscard]] reduce::ModelParamsTable read_model_params_header(
    const std::filesystem::path &source, reduce::Index slot,
    const std::vector<AcquisitionStub> &stubs = {});


/// Append labeled joint detector states on an existing sample dimension.
/// Group metadata, reference diagnostics and array labels must remain fixed.
/// Works with the native and Citlali NetCDF writers; no channel substitution.
void append_joint_timestream(int file, int sample_dimension, reduce::Index start,
                            std::span<const reduce::JointTimeStreamResult> groups);

/// File metadata at the observed acquisition extent; no detector arrays.
struct AcquisitionInfo {
    reduce::Index samples{};
    std::vector<reduce::Index> channels; // original TolTEC tone columns
    int obs_type{};                         // TolTEC: 0/1 timestream, 2/3/4 sweep
    double lo_center_hz{};
    std::optional<double> accumlen;
    std::optional<double> sample_frequency_hz;
    std::optional<reduce::Index> sweep_steps, samples_per_step;
    std::string source;
    std::string time_variable;
    std::size_t time_fields{};
    std::string acquisition_dimension;
    bool acquisition_unlimited{false};
    reduce::Index tone_header_slots{}; // capacity, never an acquired-block count
    std::map<std::string, double> metadata;
    std::vector<std::string> missing_tone_fields;
};
/// Owned low-level I/Q/time arrays, without identified block coordinates.
struct SampleChunk {
    reduce::Matrix i, q, time;
};
/// Identification policy; construction does not read or reduce detector I/Q.
struct AcquisitionOptions {
    reduce::IndexOptions indexing;
    std::vector<reduce::SampleRange> explicit_blocks;
    std::optional<reduce::Index> tone_block;
    reduce::CompletionEvidence completion;
    /// Status-only callers need no tone/model payloads, even when the observed
    /// blocks exceed legacy header capacity. tone_block requires channel axes.
    bool include_channel_axis{true};
};

class Blocks;
namespace detail { struct BlocksData; }

/// A selected acquired block retains its source and immutable identified axes.
/// No I/Q is loaded until read(). Copies share ownership, not detector arrays.
class Block {
  public:
    /// Nonnegative acquired block ID, independent of header capacity.
    [[nodiscard]] reduce::Index id() const noexcept { return id_; }
    /// Half-open absolute received-sample extent recorded at identification.
    [[nodiscard]] reduce::SampleRange samples() const;
    /// Mapper data-kind bitmask: low three bits denote sweep kinds; 8 is timestream.
    [[nodiscard]] reduce::Index data_kind() const;
    /// Recorded completion and coverage; owned by this block's shared index.
    [[nodiscard]] const reduce::BlockStatus &status() const;
    /// Original acquisition index; copy to detach from this owner's lifetime.
    [[nodiscard]] const reduce::BlockIndex &index() const;
    /// Captured acquisition metadata, available even after close/refresh.
    [[nodiscard]] const AcquisitionInfo &info() const;
    /** @brief Load received data from this block without reidentifying axes.
     * @param channels Original channel identities in desired output order;
     *                 empty selects all channels.
     * @param samples Absolute half-open sample range within this block;
     *                absent selects its whole extent.
     * @return Owned arrays and original coordinates, valid after source close.
     * @throws reduce::Error For invalid selection, closed source or stale index.
     * @note Sweep reduction subsequently requires whole identified probe dwells.
     */
    [[nodiscard]] reduce::BlockData read(
        std::span<const reduce::Index> channels = {},
        std::optional<reduce::SampleRange> samples = std::nullopt) const;
    /** @brief Read and bind this block's header model parameters.
     * @param header_slot Storage slot override; absent uses this block's ID.
     * Spare header slots never imply acquired blocks. An explicit override
     * still binds the selected model to this block. Closed/stale sources fail.
     */
    [[nodiscard]] reduce::ModelParamsTable model_params(
        std::optional<reduce::Index> header_slot = std::nullopt) const;
    /// Validate and bind an external/resident table to this block; retain provenance.
    /// Requires the original source generation to remain open.
    [[nodiscard]] reduce::ModelParamsTable bind_model_params(reduce::ModelParamsTable table) const;

  private:
    friend class Blocks;
    Block(std::shared_ptr<const detail::BlocksData> data, reduce::Index id);
    std::shared_ptr<const detail::BlocksData> data_;
    reduce::Index id_;
};

/// File-backed identified blocks. Metadata remains readable after close/refresh;
/// file access requires the original acquisition generation to remain open.
class Blocks {
  public:
    /// Read-only source axes and diagnostics; copy to obtain a detached index.
    [[nodiscard]] const reduce::BlockIndex &index() const;
    /// Completion, coverage and packet diagnostics from the same identification.
    [[nodiscard]] const reduce::AcquisitionStatus &status() const;
    /// Captured metadata, unaffected by later close/refresh.
    [[nodiscard]] const AcquisitionInfo &info() const;
    /// Number of observed blocks, not the count of allocated header slots.
    [[nodiscard]] reduce::Index size() const;
    /// Positions support negative offsets from the end; IDs remain nonnegative.
    [[nodiscard]] Block at(reduce::Index position) const;
    /// Last observed block, possibly ongoing; throws reduce::Error on empty.
    [[nodiscard]] Block last() const;
    /// Latest completed block under the recorded policy, or no value.
    [[nodiscard]] std::optional<Block> last_complete() const;
    /// Unconfirmed tail block, or no value.
    [[nodiscard]] std::optional<Block> ongoing() const;
    /// Read at(block); -1 selects last observed, not necessarily last complete.
    /// Channel and sample arguments follow Block::read().
    [[nodiscard]] reduce::BlockData read(
        reduce::Index block = -1, std::span<const reduce::Index> channels = {},
        std::optional<reduce::SampleRange> samples = std::nullopt) const;
    /// Read the bounding window of selected nonnegative block IDs in acquisition
    /// order. Empty selects all blocks; channel order may be explicitly changed.
    [[nodiscard]] reduce::BlockData read_blocks(
        std::span<const reduce::Index> blocks = {},
        std::span<const reduce::Index> channels = {},
        std::optional<reduce::SampleRange> samples = std::nullopt) const;

  private:
    friend class ToltecAcquisition;
    explicit Blocks(std::shared_ptr<const detail::BlocksData> data);
    std::shared_ptr<const detail::BlocksData> data_;
};

/// One serial NetCDF handle per reader. Parallel numerical work takes place
/// after read(), without calling NetCDF concurrently on this handle.
class ToltecAcquisition {
  public:
    /// Open a read-only source and inspect metadata; no block identification yet.
    explicit ToltecAcquisition(const std::filesystem::path &path,
                               const std::vector<AcquisitionStub> &stubs = {});
    /// Release this owner; retained Block/Blocks objects keep the source alive.
    ~ToltecAcquisition();
    ToltecAcquisition(ToltecAcquisition &&) noexcept;
    ToltecAcquisition &operator=(ToltecAcquisition &&) noexcept;
    /// Current observed metadata. The reference is invalidated by close/refresh.
    [[nodiscard]] const AcquisitionInfo &info() const;
    /// Whether this handle owns an open source; false after close or move-from.
    [[nodiscard]] bool is_open() const noexcept;
    /// Explicit close invalidates reads through all associated blocks. Merely
    /// destroying this handle allows retained blocks to keep the source alive.
    void close() noexcept;
    /// Reopen to observe a new extent; previously returned indexes describe the
    /// old observed extent; identify again before reading from the refreshed file.
    void refresh();
    /// Preferred workflow boundary: detect once, then derive coverage, completion
    /// and packet diagnostics from exactly those block/probe tables. Reads no I/Q.
    [[nodiscard]] Blocks
    identify_blocks(const AcquisitionOptions &options = {}) const;
    /// File-independent coordinate result for low-level/parity consumers.
    [[nodiscard]] reduce::BlockIndex
    identify_index(const AcquisitionOptions &options = {}) const;
    /// Read a raw absolute sample window without identified axes.
    /// Empty channel selection means all; explicit identities set column order.
    [[nodiscard]] SampleChunk read(reduce::SampleRange range,
                                   std::span<const reduce::Index> channels = {}) const;
    /// Bind the selected data to the already identified axes. No redetection.
    /// The returned object owns its data and remains usable after close/refresh.
    [[nodiscard]] reduce::BlockData read_blocks(
        const reduce::BlockIndex &index,
        std::span<const reduce::Index> blocks = {},
        std::span<const reduce::Index> channels = {},
        std::optional<reduce::SampleRange> samples = std::nullopt) const;
    /// Checked low-level single-block read; prefer Block::read() in new workflows.
    /// The index must belong to this open acquisition generation.
    [[nodiscard]] reduce::BlockData read_block(
        const reduce::BlockIndex &index, reduce::Index block,
        std::span<const reduce::Index> channels = {},
        std::optional<reduce::SampleRange> samples = std::nullopt) const;
    /// Received LO frequency in Hz, one value per acquired sample.
    [[nodiscard]] std::vector<double> lo_hz() const;
    /// Received uint32 packet counters, or no value if absent from the file.
    [[nodiscard]] std::optional<std::vector<std::uint32_t>> packet_counts() const;
    /// Raw header tone frequencies (slot, channel); slots represent capacity.
    [[nodiscard]] reduce::Matrix tone_hz() const;
    /// Acquired samples only; no tone/model header slots are read or counted.
    [[nodiscard]] reduce::BlockIndex
    sample_index(reduce::IndexOptions options = {},
                 std::span<const reduce::SampleRange> explicit_blocks = {}) const;
    /// Full acquisition tables, before numerical selection. Indexing
    /// runs once; the reducer and all table products reuse this same result.
    [[nodiscard]] reduce::BlockIndex
    index(reduce::IndexOptions options = {},
          std::span<const reduce::SampleRange> explicit_blocks = {},
          std::optional<Eigen::Index> tone_block = std::nullopt) const;
    /// Derive status for a current index under explicit completion evidence.
    [[nodiscard]] reduce::AcquisitionStatus
    status(const reduce::BlockIndex &index,
           reduce::CompletionEvidence evidence = {}) const;
    /// Resolve the selected acquired block's header model and bind it to that
    /// block. A header-slot override is explicit, never inferred from capacity.
    [[nodiscard]] reduce::ModelParamsTable
    model_params_table(const reduce::BlockIndex &index, reduce::Index block,
                      std::optional<reduce::Index> header_slot = std::nullopt) const;
    /// Low-level header inspection: a storage slot is not an acquired block.
    [[nodiscard]] reduce::ModelParamsTable read_model_params_header(reduce::Index slot) const;

  private:
    friend class Block;
    struct Impl;
    struct State;
    explicit ToltecAcquisition(std::shared_ptr<State> state);
    [[nodiscard]] Impl &get() const;
    std::shared_ptr<State> state_;
};

/// Scalar numeric ECSV profile. Names and declared frequency units are honored.
/// chan is canonical; channel_id is accepted for earlier fit reports.
/// Passing positional_channels is the opt-in migration path for v2 fit reports.
[[nodiscard]] reduce::ModelParamsTable
read_model_params_ecsv(const std::filesystem::path &path,
                      std::span<const reduce::Index> positional_channels = {});

/// Products are written to a sibling temporary file, then published without
/// replacing any existing destination. Unfinished products are removed on
/// unwind.
class TimeStreamWriter {
  public:
    /// Begin a temporary product for one block/model and an absolute sample range.
    TimeStreamWriter(const std::filesystem::path &path, const AcquisitionInfo &input,
                     const reduce::TimeStreamSolver &model_params,
                     reduce::SampleRange range, double normalization,
                     const reduce::BlockIndex *axes = nullptr);
    /// Remove an unfinished temporary product; never implicitly publish it.
    ~TimeStreamWriter();
    /// Append a contiguous chunk beginning at absolute sample coordinate start.
    void append(reduce::Index start, const reduce::TimeStreamSolverResult &solved,
                reduce::Samples time);
    /// Require complete coverage, then publish without overwriting an existing file.
    void finish();

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
/// Publish a reduced sweep NetCDF with its original axes and optional status.
void write_sweep(const std::filesystem::path &path, const AcquisitionInfo &input,
                 const reduce::ReducedSweep &sweep,
                 const reduce::AcquisitionStatus *status = nullptr);
/// Publish typed kids.fit/1 ECSV; acquisition_format opts into legacy tune export.
void write_fit_ecsv(const std::filesystem::path &path, const AcquisitionInfo &input,
                    const reduce::SweepFitResult &fit, const reduce::FitOptions &options,
                    const reduce::AcquisitionStatus &status, bool acquisition_format = false);
/// Serialize acquisition metadata and identification diagnostics as YAML.
[[nodiscard]] std::string status_yaml(const AcquisitionInfo &input,
                                       const reduce::AcquisitionStatus &status);
/// Axis product to serialize with the shared column names and units.
enum class AxisTable { block, chan, probe };
/// Publish a columnar block/channel/probe table as Tula-compatible ECSV.
void write_axis_ecsv(const std::filesystem::path &path, const AcquisitionInfo &input,
                     const reduce::BlockIndex &index, AxisTable table);

} // namespace kids::io

/** @} */
