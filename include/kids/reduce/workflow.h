#pragma once

#include <kids/reduce/block_identify.h>
#include <kids/reduce/fit.h>
#include <kids/reduce/output.h>

namespace kids::reduce {

struct Execution {
  std::string mode{"seq"}; // GrPPI seq, thr, omp
  int threads{1};
  Index chunk_samples{4096};
};
struct SolveJob {
  std::filesystem::path input, output;
  std::optional<std::filesystem::path>
      model_params_file; // absent: input header
  std::optional<Eigen::Index> model_params_block;
  std::optional<Eigen::Index> tone_block;
  std::optional<std::filesystem::path> block_output, chan_output, probe_output;
  bool positional_model_params{false};
  std::optional<double> model_params_accumlen;
  std::optional<double> normalization;
  std::vector<Index> channels; // empty: all input channels
  std::optional<SampleRange> samples;
  Execution execution;
};
struct SweepInput {
  std::filesystem::path input;
  IndexOptions indexing;
  std::vector<SampleRange> explicit_blocks;
  std::vector<Eigen::Index> blocks;
  bool all_blocks{false}; // all acquired sweeps, including ongoing; overrides
                          // default selection
  bool rolling{false};    // false: acquisition's post-block subprocess contract
  bool accept_sweep_heuristic{false};
  double sweep_completion_fraction{0.9};
  std::optional<Index> completed_through;
  std::vector<Index> channels;
  SweepGrouping grouping{SweepGrouping::frequency};
  bool uncertainty{true};
};
struct SweepJob {
  SweepInput sweep;
  std::filesystem::path output;
  std::optional<std::filesystem::path> block_output, chan_output, probe_output;
};
struct Report {
  std::size_t samples{}, channels{}, blocks{}, probes{};
};
struct FitJob {
  SweepInput sweep;
  std::filesystem::path
      output; // kids.fit/1 ECSV; empty derives input stem in CWD
  std::optional<std::filesystem::path> block_output, chan_output, probe_output;
  FitOptions fitting;
  Execution execution;
  std::optional<std::filesystem::path> processed_output;
  std::optional<std::filesystem::path>
      legacy_output; // optional 14-column v1 compatibility export
};

// Owns no global pool. Thread count is explicit so callers can budget the
// resources of thirteen simultaneous acquisition processes.
[[nodiscard]] TimeStreamSolverResult solve(Samples i, Samples q,
                                           const TimeStreamSolver &model_params,
                                           double normalization,
                                           const Execution &execution = {});
[[nodiscard]] Report run(const SolveJob &job);
[[nodiscard]] Report run(const SweepJob &job);
[[nodiscard]] SweepFitResult fit(const ReducedSweep &sweep,
                                 const FitOptions &options = {},
                                 const Execution &execution = {});
[[nodiscard]] Report run(const FitJob &job);

// Scientific operations may be composed in resident or standalone workflows.
class SweepFitter {
public:
  explicit SweepFitter(FitOptions options = {}, Execution execution = {})
      : options_(std::move(options)), execution_(std::move(execution)) {}
  [[nodiscard]] SweepFitResult operator()(const ReducedSweep &sweep) const {
    return fit(sweep, options_, execution_);
  }

private:
  FitOptions options_;
  Execution execution_;
};
struct TimestreamReduceConfig {
  double normalization{1.};
  Execution execution;
};
class TimestreamReduce {
public:
  explicit TimestreamReduce(TimestreamReduceConfig config = {})
      : config_(std::move(config)) {}
  [[nodiscard]] TimeStreamSolverResult
  operator()(TimestreamView input, const TimeStreamSolver &solver) const {
    return solve(input.I(), input.Q(), solver, config_.normalization,
                 config_.execution);
  }

private:
  TimestreamReduceConfig config_;
};
} // namespace kids::reduce
