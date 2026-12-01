#pragma once

/** @file
 * @brief Composable reduction steps, GrPPI execution and standalone file drivers.
 * @ingroup kids_workflow
 */
/** @addtogroup kids_workflow
 * @{
 */

#include <algorithm>
#include <kids/reduce/block_identify.h>
#include <kids/reduce/fit.h>
#include <kids/reduce/output.h>

namespace kids::reduce {

/// Explicit GrPPI policy; no process-global pool or implicit resource budget.
struct Execution {
  std::string mode{"seq"}; ///< GrPPI seq, thr or omp (if built with OpenMP).
  int threads{1}; ///< Worker count for a parallel policy.
  Index chunk_samples{4096}; ///< Received sample rows per timestream chunk.
};
/// Standalone single-block timestream solve, including model source and products.
struct SolveConfig {
  std::filesystem::path input, output;
  std::vector<io::AcquisitionStub> stubs; // exact ordered model-header applications
  std::optional<std::filesystem::path>
      model_params_file; // absent: input header
  std::optional<Eigen::Index> model_params_block; // header-slot override, not input selection
  std::optional<Eigen::Index> tone_block;
  std::optional<std::filesystem::path> block_output, chan_output, probe_output;
  bool positional_model_params{false};
  std::optional<double> model_params_accumlen;
  std::optional<double> normalization;
  std::vector<Index> channels; // empty: all input channels
  std::vector<Index> blocks; // one input block; empty selects the sole timestream block
  std::optional<SampleRange> samples;
  Execution execution;
};
/// File and explicit selection/completion policy shared by sweep and fit drivers.
/// Defaults implement the acquisition controller's post-sweep subprocess contract.
struct SweepInput {
  std::filesystem::path input;
  IndexOptions indexing;
  std::vector<SampleRange> explicit_blocks;
  std::vector<Eigen::Index> blocks;
  bool all_blocks{false}; // all acquired sweeps, including ongoing; overrides
                          /// default selection
  bool rolling{false};    // false: acquisition's post-block subprocess contract
  bool accept_sweep_heuristic{false};
  double sweep_completion_fraction{0.9};
  std::optional<Index> completed_through;
  std::vector<Index> channels;
};
/// Standalone sweep reduction with a NetCDF destination and optional axis tables.
struct SweepConfig {
  SweepInput sweep;
  std::filesystem::path output;
  std::optional<std::filesystem::path> block_output, chan_output, probe_output;
};
/// Dimensions/counts processed by a completed file workflow.
struct Report {
  std::size_t samples{}, channels{}, blocks{}, probes{};
};
/// Standalone fitting with typed ECSV and optional reduced/legacy/axis products.
struct FitConfig {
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

/// Owns no global pool. Thread count is explicit so callers can budget the
/// resources of thirteen simultaneous acquisition processes.
[[nodiscard]] TimeStreamSolverResult solve(Samples i, Samples q,
                                           const TimeStreamSolver &model_params,
                                           double normalization,
                                           const Execution &execution = {});
/// Select one timestream block, solve chunks with its model and publish output.
[[nodiscard]] Report run(const SolveConfig &config);
/// Identify/select sweeps, reduce their authoritative dwells and publish output.
[[nodiscard]] Report run(const SweepConfig &config);
/// Fit one reduced sweep block; retain channel order, rows and per-channel flags.
[[nodiscard]] SweepFitResult fit(const ReducedSweep &sweep,
                                 const FitOptions &options = {},
                                 const Execution &execution = {});
/// Reduce a selected sweep, fit it and publish the configured products.
[[nodiscard]] Report run(const FitConfig &config);

/// Fit a reduced sweep using explicit scientific options and execution policy.
/// No file I/O occurs here; publication belongs to DataProdOutput or run().
/// @ingroup kids_reduce
class SweepFitter {
public:
  /// Store fit behavior and worker policy; no data is fitted during construction.
  explicit SweepFitter(FitOptions options = {}, Execution execution = {})
      : options_(std::move(options)), execution_(std::move(execution)) {}
  /// Fit one selected block, retaining all input tone rows and their order.
  [[nodiscard]] SweepFitResult operator()(const ReducedSweep &sweep) const {
    return fit(sweep, options_, execution_);
  }

private:
  FitOptions options_;
  Execution execution_;
};
/// Numerical scale and explicit execution policy for a bound timestream block.
struct TimestreamReduceConfig {
  double normalization{1.}; ///< I/Q divisor; use iq_normalization() for accumulation lengths.
  Execution execution;
};
/// Solve a single identified timestream block using that block's prepared model.
/// Requires matching block ID, acquisition generation and ordered channel IDs.
/// Already-loaded data and its solver remain usable together after source close.
/// @ingroup kids_reduce
class TimestreamReduce {
public:
  /// Store numerical/execution settings; the call supplies data and model.
  explicit TimestreamReduce(TimestreamReduceConfig config = {})
      : config_(std::move(config)) {}
  /// Validate a borrowed block view and solve. Partial windows within the block
  /// are supported; mixed blocks, unbound or mismatched models raise Error.
  [[nodiscard]] TimeStreamSolverResult
  operator()(BlockView data, const TimeStreamSolver &solver) const {
    validate_block_data(data);
    const auto blocks = select_blocks(data.index, data.blocks);
    if (blocks.size() != 1 || data.index.block_table.data_kind(blocks.front()) != 8)
      throw Error(ErrorCode::selection, "TimestreamReduce requires one timestream block");
    if (solver.model_params().block != blocks.front() ||
        solver.model_params().source_token != data.index.source_token)
      throw Error(ErrorCode::selection, "solver model parameters belong to a different or unbound block");
    if (!std::ranges::equal(data.channels, solver.model_params().channels))
      throw Error(ErrorCode::selection, "block channels disagree with solver model channels");
    return solve(data.i, data.q, solver, config_.normalization, config_.execution);
  }
  /// Solve owned block data through the same borrowed-view implementation.
  [[nodiscard]] TimeStreamSolverResult
  operator()(const BlockData &data, const TimeStreamSolver &solver) const {
    return (*this)(data.view(), solver);
  }

private:
  TimestreamReduceConfig config_;
};
} // namespace kids::reduce

/** @} */
