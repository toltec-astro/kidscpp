#pragma once

#include <filesystem>
#include <kids/reduction/sweep.h>
#include <kids/reduction/acquisition.h>
#include <kids/reduction/timestream.h>
#include <kids/reduction/fit.h>
#include <map>
#include <memory>

namespace kids::io {

struct AcquisitionInfo {
    reduction::Index samples{};
    std::vector<reduction::Index> channels; // original TolTEC tone columns
    int obs_type{};                         // TolTEC: 0/1 timestream, 2/3/4 sweep
    double lo_center_hz{};
    std::optional<double> accumlen;
    std::optional<double> sample_frequency_hz;
    std::optional<reduction::Index> sweep_steps, samples_per_step;
    std::string source;
    std::string time_variable;
    std::size_t time_fields{};
    std::string acquisition_dimension;
    bool acquisition_unlimited{false};
    reduction::Index tone_header_slots{}; // capacity, never an acquired-block count
    std::map<std::string, double> metadata;
    std::vector<std::string> missing_tone_fields;
};
struct SampleChunk {
    reduction::Matrix i, q, time;
};
struct AcquisitionOptions {
    reduction::IndexOptions indexing;
    std::vector<reduction::SampleRange> explicit_blocks;
    std::optional<reduction::Index> tone_block;
    reduction::CompletionEvidence completion;
    // Status-only callers need no tone/model payloads, even when the observed
    // blocks exceed legacy header capacity. tone_block requires channel axes.
    bool include_channel_axis{true};
};

// One serial NetCDF handle per reader. Parallel numerical work takes place
// after read(), without calling NetCDF concurrently on this handle.
class ToltecReader {
  public:
    explicit ToltecReader(const std::filesystem::path &path);
    ~ToltecReader();
    ToltecReader(ToltecReader &&) noexcept;
    ToltecReader &operator=(ToltecReader &&) noexcept;
    [[nodiscard]] const AcquisitionInfo &info() const noexcept;
    // Reopen to observe a new extent; previously returned indexes describe the
    // old snapshot and must not be reused. A snapshot is not a writer commit.
    void refresh();
    // Preferred workflow boundary: detect once, then derive coverage, completion
    // and packet diagnostics from exactly those block/probe tables. Reads no I/Q.
    [[nodiscard]] reduction::IndexedAcquisition
    inspect(const AcquisitionOptions &options = {}) const;
    [[nodiscard]] SampleChunk read(reduction::SampleRange range,
                                   std::span<const reduction::Index> channels = {}) const;
    [[nodiscard]] std::vector<double> lo_hz() const;
    [[nodiscard]] std::optional<std::vector<std::uint32_t>> packet_counts() const;
    [[nodiscard]] reduction::Matrix tone_hz() const;
    // Acquired samples only; no tone/model header slots are read or counted.
    [[nodiscard]] reduction::AcquisitionIndex
    sample_index(reduction::IndexOptions options = {},
                 std::span<const reduction::SampleRange> explicit_blocks = {}) const;
    // Full acquisition tables, before numerical selection/grouping. Indexing
    // runs once; the reducer and all table products reuse this same result.
    [[nodiscard]] reduction::AcquisitionIndex
    index(reduction::IndexOptions options = {},
          std::span<const reduction::SampleRange> explicit_blocks = {},
          std::optional<Eigen::Index> tone_block = std::nullopt) const;
    [[nodiscard]] reduction::AcquisitionStatus
    status(const reduction::AcquisitionIndex &index,
           reduction::CompletionEvidence evidence = {}) const;
    // Multiple model blocks require an explicit choice. Model f_in is retained.
    [[nodiscard]] reduction::Calibration
    header_calibration(std::optional<Eigen::Index> block = std::nullopt) const;

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

// Scalar numeric ECSV profile. Names and declared frequency units are honored.
// chan is canonical; channel_id is accepted for earlier fit reports.
// Passing positional_channels is the opt-in migration path for v2 fit reports.
[[nodiscard]] reduction::Calibration
read_calibration_ecsv(const std::filesystem::path &path,
                      std::span<const reduction::Index> positional_channels = {});

// Products are written to a sibling temporary file, then published without
// replacing any existing destination. Unfinished products are removed on
// unwind.
class TimeStreamWriter {
  public:
    TimeStreamWriter(const std::filesystem::path &path, const AcquisitionInfo &input,
                     const reduction::PreparedCalibration &calibration,
                     reduction::SampleRange range, double normalization,
                     const reduction::AcquisitionIndex *axes = nullptr);
    ~TimeStreamWriter();
    void append(reduction::Index start, const reduction::SolvedTimeStream &solved,
                reduction::Samples time);
    void finish();

  private:
    struct Impl;
    std::unique_ptr<Impl> impl_;
};
void write_sweep(const std::filesystem::path &path, const AcquisitionInfo &input,
                 const reduction::ReducedSweep &sweep,
                 const reduction::AcquisitionStatus *status = nullptr);
void write_fit_ecsv(const std::filesystem::path &path, const AcquisitionInfo &input,
                    const reduction::FittedSweep &fit, const reduction::FitOptions &options,
                    const reduction::AcquisitionStatus &status, bool acquisition_format = false);
[[nodiscard]] std::string status_yaml(const AcquisitionInfo &input,
                                       const reduction::AcquisitionStatus &status);
enum class AxisTable { block, chan, probe };
void write_axis_ecsv(const std::filesystem::path &path, const AcquisitionInfo &input,
                     const reduction::AcquisitionIndex &index, AxisTable table);

} // namespace kids::io
