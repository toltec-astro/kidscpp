#pragma once

#include <filesystem>
#include <kids/reduce/sweep.h>
#include <kids/data/block_data.h>
#include <kids/reduce/timestream.h>
#include <kids/reduce/fit.h>
#include <map>
#include <memory>

namespace kids::io {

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
struct SampleChunk {
    reduce::Matrix i, q, time;
};
struct AcquisitionOptions {
    reduce::IndexOptions indexing;
    std::vector<reduce::SampleRange> explicit_blocks;
    std::optional<reduce::Index> tone_block;
    reduce::CompletionEvidence completion;
    // Status-only callers need no tone/model payloads, even when the observed
    // blocks exceed legacy header capacity. tone_block requires channel axes.
    bool include_channel_axis{true};
};

// One serial NetCDF handle per reader. Parallel numerical work takes place
// after read(), without calling NetCDF concurrently on this handle.
class ToltecAcquisition {
  public:
    explicit ToltecAcquisition(const std::filesystem::path &path);
    ~ToltecAcquisition();
    ToltecAcquisition(ToltecAcquisition &&) noexcept;
    ToltecAcquisition &operator=(ToltecAcquisition &&) noexcept;
    [[nodiscard]] const AcquisitionInfo &info() const noexcept;
    // Reopen to observe a new extent; previously returned indexes describe the
    // old observed extent; identify again before reading from the refreshed file.
    void refresh();
    // Preferred workflow boundary: detect once, then derive coverage, completion
    // and packet diagnostics from exactly those block/probe tables. Reads no I/Q.
    [[nodiscard]] reduce::BlockIndex
    identify_blocks(const AcquisitionOptions &options = {}) const;
    [[nodiscard]] SampleChunk read(reduce::SampleRange range,
                                   std::span<const reduce::Index> channels = {}) const;
    // Bind the selected data to the already identified axes. No redetection.
    // The returned object owns its data and remains usable after close/refresh.
    [[nodiscard]] reduce::BlockData read_blocks(
        const reduce::BlockIndex &index,
        std::span<const reduce::Index> blocks = {},
        std::span<const reduce::Index> channels = {},
        std::optional<reduce::SampleRange> samples = std::nullopt) const;
    [[nodiscard]] reduce::BlockData read_block(
        const reduce::BlockIndex &index, reduce::Index block,
        std::span<const reduce::Index> channels = {},
        std::optional<reduce::SampleRange> samples = std::nullopt) const;
    [[nodiscard]] std::vector<double> lo_hz() const;
    [[nodiscard]] std::optional<std::vector<std::uint32_t>> packet_counts() const;
    [[nodiscard]] reduce::Matrix tone_hz() const;
    // Acquired samples only; no tone/model header slots are read or counted.
    [[nodiscard]] reduce::BlockIndex
    sample_index(reduce::IndexOptions options = {},
                 std::span<const reduce::SampleRange> explicit_blocks = {}) const;
    // Full acquisition tables, before numerical selection. Indexing
    // runs once; the reducer and all table products reuse this same result.
    [[nodiscard]] reduce::BlockIndex
    index(reduce::IndexOptions options = {},
          std::span<const reduce::SampleRange> explicit_blocks = {},
          std::optional<Eigen::Index> tone_block = std::nullopt) const;
    [[nodiscard]] reduce::AcquisitionStatus
    status(const reduce::BlockIndex &index,
           reduce::CompletionEvidence evidence = {}) const;
    // Multiple model blocks require an explicit choice. Model f_in is retained.
    [[nodiscard]] reduce::ModelParamsTable
    model_params_table(std::optional<Eigen::Index> block = std::nullopt) const;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

// Scalar numeric ECSV profile. Names and declared frequency units are honored.
// chan is canonical; channel_id is accepted for earlier fit reports.
// Passing positional_channels is the opt-in migration path for v2 fit reports.
[[nodiscard]] reduce::ModelParamsTable
read_model_params_ecsv(const std::filesystem::path &path,
                      std::span<const reduce::Index> positional_channels = {});

// Products are written to a sibling temporary file, then published without
// replacing any existing destination. Unfinished products are removed on
// unwind.
class TimeStreamWriter {
  public:
    TimeStreamWriter(const std::filesystem::path &path, const AcquisitionInfo &input,
                     const reduce::TimeStreamSolver &model_params,
                     reduce::SampleRange range, double normalization,
                     const reduce::BlockIndex *axes = nullptr);
    ~TimeStreamWriter();
    void append(reduce::Index start, const reduce::TimeStreamSolverResult &solved,
                reduce::Samples time);
    void finish();

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
void write_sweep(const std::filesystem::path &path, const AcquisitionInfo &input,
                 const reduce::ReducedSweep &sweep,
                 const reduce::AcquisitionStatus *status = nullptr);
void write_fit_ecsv(const std::filesystem::path &path, const AcquisitionInfo &input,
                    const reduce::SweepFitResult &fit, const reduce::FitOptions &options,
                    const reduce::AcquisitionStatus &status, bool acquisition_format = false);
[[nodiscard]] std::string status_yaml(const AcquisitionInfo &input,
                                       const reduce::AcquisitionStatus &status);
enum class AxisTable { block, chan, probe };
void write_axis_ecsv(const std::filesystem::path &path, const AcquisitionInfo &input,
                     const reduce::BlockIndex &index, AxisTable table);

} // namespace kids::io
