#pragma once

#include <kids/io/reduction.h>
#include <kids/reduction/fit.h>

namespace kids::workflow {

struct Execution {
    std::string mode{"seq"}; // GrPPI seq, thr, omp
    int threads{1};
    reduction::Index chunk_samples{4096};
};
struct SolveJob {
    std::filesystem::path input, output;
    std::optional<std::filesystem::path> calibration_file; // absent: input header
    std::optional<Eigen::Index> calibration_block;
    std::optional<Eigen::Index> tone_block;
    std::optional<std::filesystem::path> block_output, chan_output, probe_output;
    bool positional_calibration{false};
    std::optional<double> calibration_accumlen;
    std::optional<double> normalization;
    std::vector<reduction::Index> channels; // empty: all input channels
    std::optional<reduction::SampleRange> samples;
    Execution execution;
};
struct SweepJob {
    std::filesystem::path input, output;
    std::optional<std::filesystem::path> block_output, chan_output, probe_output;
    reduction::IndexOptions indexing;
    std::vector<reduction::SampleRange> explicit_blocks;
    std::vector<Eigen::Index> blocks;
    bool all_blocks{false}; // all acquired sweeps, including ongoing; overrides
                            // default selection
    bool rolling{false};    // false: acquisition's post-block subprocess contract
    bool accept_sweep_heuristic{false};
    double sweep_completion_fraction{0.9};
    std::optional<reduction::Index> completed_through;
    std::vector<reduction::Index> channels;
    reduction::SweepGrouping grouping{reduction::SweepGrouping::frequency};
    bool uncertainty{true};
};
struct Report {
    std::size_t samples{}, channels{}, blocks{}, probes{};
};
struct FitJob {
    SweepJob sweep; // output is typed kids.fit/1 ECSV; empty derives input stem in CWD
    reduction::FitOptions fitting;
    Execution execution;
    std::optional<std::filesystem::path> processed_output;
    std::optional<std::filesystem::path>
        legacy_output; // optional 14-column v1 compatibility export
};

// Owns no global pool. Thread count is explicit so callers can budget the
// resources of thirteen simultaneous acquisition processes.
[[nodiscard]] reduction::SolvedTimeStream solve(reduction::Samples i, reduction::Samples q,
                                                const reduction::PreparedCalibration &calibration,
                                                double normalization,
                                                const Execution &execution = {});
[[nodiscard]] Report run(const SolveJob &job);
[[nodiscard]] Report run(const SweepJob &job);
[[nodiscard]] reduction::FittedSweep fit(const reduction::ReducedSweep &sweep,
                                         const reduction::FitOptions &options = {},
                                         const Execution &execution = {});
[[nodiscard]] Report run(const FitJob &job);

} // namespace kids::workflow
