#include <exception>
#include <kids/reduce/workflow.h>
#include <limits>
#include <set>
#include <tula/grppi.h>
#include <tula/logging.h>

namespace kids::reduce {
namespace {
template <class E> grppi::dynamic_execution parallel(int threads) {
  if constexpr (grppi::is_supported<E>()) {
    return grppi::dynamic_execution{E{threads}};
  } else {
    throw Error(ErrorCode::input,
                "requested GrPPI execution backend is not compiled in");
  }
}
grppi::dynamic_execution policy(const Execution &e) {
  if (e.threads <= 0 || e.chunk_samples <= 0) {
    throw Error(ErrorCode::input,
                "thread count and chunk size must be positive");
  }
  if (e.mode == "seq") {
    if (e.threads != 1) {
      throw Error(ErrorCode::input, "sequential execution requires threads=1");
    }
    return grppi::dynamic_execution{grppi::sequential_execution{}};
  }
  if (e.mode == "thr") {
    return parallel<grppi::parallel_execution_native>(e.threads);
  }
  if (e.mode == "omp") {
    return parallel<grppi::parallel_execution_omp>(e.threads);
  }
  throw Error(ErrorCode::input, "unsupported execution mode: " + e.mode);
}
void output_path(const std::filesystem::path &path) {
  if (path.empty()) {
    throw Error(ErrorCode::input, "output path is required");
  }
  if (std::filesystem::exists(path)) {
    throw Error(ErrorCode::input, "output already exists: " + path.string());
  }
  const auto parent =
      path.has_parent_path() ? path.parent_path() : std::filesystem::path{"."};
  if (!std::filesystem::is_directory(parent)) {
    throw Error(ErrorCode::input,
                "output directory does not exist: " + parent.string());
  }
}
template <class Job> void check_outputs(const Job &job) {
  std::set<std::filesystem::path> paths;
  for (const auto &path : {std::optional{job.output}, job.block_output,
                           job.chan_output, job.probe_output}) {
    if (path) {
      output_path(*path);
      if (!paths.insert(std::filesystem::weakly_canonical(*path)).second) {
        throw Error(ErrorCode::input, "output paths must be distinct");
      }
    }
  }
}
template <class Job>
void write_tables(const Job &job, const io::AcquisitionInfo &info,
                  const BlockIndex &index) {
  for (const auto &[path, table] :
       {std::pair{job.block_output, io::AxisTable::block},
        {job.chan_output, io::AxisTable::chan},
        {job.probe_output, io::AxisTable::probe}}) {
    if (path) {
      io::write_axis_ecsv(*path, info, index, table);
      spdlog::info("wrote axis table {}", path->string());
    }
  }
}
} // namespace

DataProdOutput::DataProdOutput(DataProdOutputConfig config)
    : config_(std::move(config)) {
  check_outputs(config_);
}
void DataProdOutput::axes(const io::AcquisitionInfo &info,
                          const BlockIndex &index) const {
  write_tables(config_, info, index);
}
void DataProdOutput::operator()(const io::AcquisitionInfo &info,
                                const ReducedSweep &data,
                                const AcquisitionStatus &status) const {
  io::write_sweep(config_.output, info, data, &status);
  axes(info, data.index);
}
void DataProdOutput::operator()(const io::AcquisitionInfo &info,
                                const SweepFitResult &data,
                                const FitOptions &options,
                                const AcquisitionStatus &status,
                                const BlockIndex &index) const {
  axes(info, index);
  io::write_fit_ecsv(config_.output, info, data, options, status);
}
io::TimeStreamWriter DataProdOutput::timestream(const io::AcquisitionInfo &info,
                                                const TimeStreamSolver &solver,
                                                SampleRange samples,
                                                double normalization,
                                                const BlockIndex &index) const {
  return io::TimeStreamWriter(config_.output, info, solver, samples,
                              normalization, &index);
}

TimeStreamSolverResult solve(Samples i, Samples q, const TimeStreamSolver &cal,
                             double norm, const Execution &e) {
  auto ex = policy(e);
  if (i.rows() != q.rows() || i.cols() != q.cols() ||
      i.cols() != cal.channels()) {
    throw Error(ErrorCode::shape, "invalid input shapes for parallel solve");
  }
  if (e.mode == "seq" || i.rows() <= e.chunk_samples) {
    return solve_timestream(i, q, cal, norm);
  }
  TimeStreamSolverResult out{Matrix(i.rows(), i.cols()),
                             Matrix(i.rows(), i.cols()),
                             Mask(i.rows(), i.cols())};
  std::vector<SampleRange> chunks;
  for (Index start = 0; start < i.rows();) {
    auto end = start + std::min(e.chunk_samples, i.rows() - start);
    chunks.push_back({start, end});
    start = end;
  }
  std::vector<std::exception_ptr> errors(chunks.size());
  std::vector<std::size_t> jobs(chunks.size()), done(chunks.size());
  std::iota(jobs.begin(), jobs.end(), 0);
  grppi::map(ex, jobs, done, [&](std::size_t index) {
    try {
      const auto range = chunks[index];
      SolveWorkspace w;
      solve_into(i.middleRows(range.begin, range.size()),
                 q.middleRows(range.begin, range.size()), cal, norm,
                 out.x.middleRows(range.begin, range.size()),
                 out.r.middleRows(range.begin, range.size()),
                 out.flags.middleRows(range.begin, range.size()), w);
    } catch (...) {
      errors[index] = std::current_exception();
    }
    return index;
  });
  for (auto error : errors) {
    if (error) {
      std::rethrow_exception(error);
    }
  }
  return out;
}

Report run(const SolveJob &job) {
  tula::logging::scoped_timeit timing("timestream reduction");
  spdlog::info("reading {}", job.input.string());
  (void)policy(job.execution);
  check_outputs(job);
  if (job.model_params_file && job.model_params_block) {
    throw Error(ErrorCode::input,
                "model_params block applies only to the header");
  }
  if (!job.model_params_file && job.positional_model_params) {
    throw Error(ErrorCode::input, "positional alignment applies only to ECSV");
  }
  io::ToltecReader input(job.input);
  const auto &info = input.info();
  if (info.obs_type >= 2) {
    throw Error(ErrorCode::input,
                "solve requires a timestream; use sweep for sweep preparation");
  }
  auto channels = job.channels.empty() ? info.channels : job.channels;
  (void)select_channels(info.channels, channels);
  auto range = job.samples.value_or(SampleRange{0, info.samples});
  if (range.begin < 0 || range.end < range.begin || range.end > info.samples) {
    throw Error(ErrorCode::selection, "sample range is outside input");
  }
  auto model_params = job.model_params_file
                          ? io::read_model_params_ecsv(
                                *job.model_params_file,
                                job.positional_model_params
                                    ? std::span<const Index>{info.channels}
                                    : std::span<const Index>{})
                          : input.model_params_table(job.model_params_block);
  if (job.model_params_accumlen) {
    if (model_params.accumlen &&
        *model_params.accumlen != *job.model_params_accumlen) {
      throw Error(
          ErrorCode::normalization,
          "supplied accumulation length conflicts with model_params metadata");
    }
    model_params.accumlen = job.model_params_accumlen;
  }
  auto prepared = TimeStreamSolver(model_params, channels);
  const auto unusable =
      prepared.flags()
          .unaryExpr([](auto f) { return (f & unusable_model) != 0; })
          .count();
  if (unusable)
    spdlog::warn("retaining {} unusable model_params channels as flagged NaN",
                 unusable);
  double norm;
  if (job.normalization) {
    norm = *job.normalization;
  } else {
    if (!info.accumlen || !model_params.accumlen) {
      throw Error(ErrorCode::normalization,
                  "normalization requires data and model_params accumulation "
                  "lengths; supply "
                  "--model_params-accumlen or --normalization");
    }
    norm = iq_normalization(*info.accumlen, *model_params.accumlen);
  }
  const auto acquisition = BlockIdentify({.tone_block = job.tone_block})(input);
  const auto &index = acquisition.index;
  spdlog::info("model_params={} normalization={} execution={} threads={}",
               model_params.source, norm, job.execution.mode,
               job.execution.threads);
  spdlog::info("indexed {} blocks, {} probes, {} channel entries",
               index.block_table.size(), index.probe_axis.size(),
               index.chan_axis.size());
  DataProdOutput products(
      {job.output, job.block_output, job.chan_output, job.probe_output});
  auto output = products.timestream(info, prepared, range, norm, index);
  if (job.execution.chunk_samples >
      std::numeric_limits<Index>::max() / job.execution.threads) {
    throw Error(ErrorCode::input, "execution batch size overflows");
  }
  const auto batch = job.execution.chunk_samples * job.execution.threads;
  for (auto start = range.begin; start < range.end;) {
    const auto stop = start + std::min(batch, range.end - start);
    auto data = input.read({start, stop}, channels);
    auto result =
        TimestreamReduce({norm, job.execution})({data.i, data.q}, prepared);
    output.append(start, result, data.time);
    spdlog::debug("solved samples [{}, {})", start, stop);
    start = stop;
  }
  output.finish();
  products.axes(info, index);
  spdlog::info("wrote solved timestream {}", job.output.string());
  return {static_cast<std::size_t>(range.size()), channels.size(),
          static_cast<std::size_t>(index.block_table.size()),
          static_cast<std::size_t>(index.probe_axis.size())};
}

namespace {
struct SweepPreparation {
  io::AcquisitionInfo info;
  ReducedSweep reduced;
  AcquisitionStatus status;
  Index samples_read;
};
SweepPreparation prepare_sweep_job(const SweepInput &job) {
  spdlog::info("reading {}", job.input.string());
  if (job.indexing.sample_origin != 0) {
    throw Error(ErrorCode::selection,
                "file sweep indexing starts at sample zero");
  }
  io::ToltecReader input(job.input);
  const auto &info = input.info();
  const auto acquisition = BlockIdentify(
      {.indexing = job.indexing,
       .explicit_blocks = job.explicit_blocks,
       .completion = {
           job.completed_through, !job.rolling && !job.completed_through,
           job.accept_sweep_heuristic, job.sweep_completion_fraction}})(input);
  const auto &index = acquisition.index;
  const auto &status = acquisition.status;
  spdlog::info("indexed {} blocks, {} probes, {} channel entries",
               index.block_table.size(), index.probe_axis.size(),
               index.chan_axis.size());
  if (job.all_blocks && !job.blocks.empty())
    throw Error(ErrorCode::selection,
                "all_blocks and explicit blocks are mutually exclusive");
  auto blocks = job.blocks;
  if (blocks.empty()) {
    for (const auto &block : status.blocks) {
      if (!(block.data_kind & 7))
        continue;
      if (job.all_blocks)
        blocks.push_back(block.block);
      else if (block.complete())
        blocks = {block.block};
    }
    if (blocks.empty())
      throw Error(ErrorCode::selection,
                  job.all_blocks ? "no acquired sweep block in this snapshot"
                                 : "no completed sweep block in this snapshot");
  }
  for (const auto &block : status.blocks)
    if (block.expected_samples_present == false)
      spdlog::warn("block {} has fewer/different samples than declared; "
                   "completion is reported separately",
                   block.block);
  for (auto b : blocks)
    spdlog::info("reducing sweep block {}", b);
  if (status.packet_check && !status.packet_check->gaps.empty())
    spdlog::warn("within-probe packet continuity: {} missing IDs, {} "
                 "duplicates, {} backwards; preserving received LO/I/Q pairs",
                 status.packet_check->missing_packet_ids,
                 status.packet_check->duplicates,
                 status.packet_check->backwards);
  for (auto b : blocks)
    if (b >= 0 && b < static_cast<Index>(status.blocks.size()) &&
        status.blocks[b].completion ==
            CompletionSource::sample_coverage_heuristic)
      spdlog::info("block {} selected using the {} sweep coverage heuristic", b,
                   job.sweep_completion_fraction);
  SampleRange window{info.samples, 0};
  std::set<Index> selected;
  for (auto b : blocks) {
    if (b < 0 || b >= index.block_table.size() || !selected.insert(b).second)
      throw Error(ErrorCode::selection,
                  "selected block is missing or duplicated");
    if (!(index.block_table.data_kind(b) & 7))
      throw Error(ErrorCode::selection, "selected block is not a sweep");
    window.begin = std::min(window.begin, index.block_table.sample_start(b));
    window.end = std::max(window.end, index.block_table.sample_end(b));
  }
  // Block-major concatenation in the channel table is already a contiguous
  // (block, channel) Eigen view; do not read or reconstruct the header again.
  const Eigen::Map<const Matrix> tones(index.chan_axis.f_tone.data(),
                                       index.block_table.size(),
                                       info.channels.size());
  // An ongoing tail is never read just to reduce an earlier completed block.
  auto data = input.read(window);
  auto result = SweepReduce(
      {job.channels, blocks, job.grouping, job.uncertainty})(
      data.i, data.q, index, info.channels, tones, info.lo_center_hz, window);
  return {info, std::move(result), status, window.size()};
}
Report report(const SweepPreparation &p) {
  return {static_cast<std::size_t>(p.samples_read), p.reduced.channels.size(),
          static_cast<std::size_t>(p.reduced.index.block_table.size()),
          static_cast<std::size_t>(p.reduced.index.probe_axis.size())};
}
} // namespace
Report run(const SweepJob &job) {
  tula::logging::scoped_timeit timing("sweep reduction");
  check_outputs(job);
  const auto p = prepare_sweep_job(job.sweep);
  DataProdOutput({job.output, job.block_output, job.chan_output,
                  job.probe_output})(p.info, p.reduced, p.status);
  spdlog::info("wrote reduced sweep {}", job.output.string());
  return report(p);
}

SweepFitResult fit(const ReducedSweep &sweep, const FitOptions &options,
                   const Execution &execution) {
  validate_fit_options(options);
  auto ex = policy(execution);
  const auto &data = sweep;
  const auto signals = sweep.view();
  validate_index(data.index);
  if (data.grouping != SweepGrouping::frequency || data.channels.empty() ||
      select_channels(data.input_channels, data.channels) != data.columns)
    throw Error(
        ErrorCode::selection,
        "fit requires a frequency-grouped sweep with valid channel mapping");
  if (data.bins.empty())
    throw Error(ErrorCode::selection, "cannot fit an empty sweep");
  const auto block = data.bins.front().block;
  if (block < 0 || block >= data.index.block_table.size())
    throw Error(ErrorCode::selection,
                "fit block is outside the acquisition index");
  for (const auto &bin : data.bins)
    if (bin.block != block)
      throw Error(ErrorCode::selection,
                  "a tune report requires exactly one sweep block");
  const Index rows = data.bins.size(), cols = data.channels.size();
  for (const auto *array : {&sweep.i, &sweep.q, &sweep.frequency_hz})
    if (array->rows() != rows || array->cols() != cols)
      throw Error(ErrorCode::shape,
                  "fit sweep arrays do not match the reduced axes");
  if (options.use_uncertainty &&
      (sweep.std_i.rows() != rows || sweep.std_q.rows() != rows ||
       sweep.std_i.cols() != cols || sweep.std_q.cols() != cols ||
       sweep.acquired.size() != static_cast<std::size_t>(rows)))
    throw Error(ErrorCode::shape,
                "fit requires reduced uncertainties and received counts");
  if (data.columns.size() != data.channels.size() ||
      data.index.chan_axis.size() == 0)
    throw Error(ErrorCode::shape,
                "fit requires the original channel axis and selected columns");
  SweepFitResult result;
  result.block = block;
  auto &cal = result.model_params;
  cal.channels = data.channels;
  std::vector<ChannelFit> fits(cols);
  cal.f_in_hz.resize(cols);
  cal.f_out_hz.resize(cols);
  cal.fit_flags.resize(cols);
  result.diagnostics.resize(cols);
  std::vector<Index> jobs(cols), done(cols);
  std::iota(jobs.begin(), jobs.end(), Index{0});
  std::vector<std::exception_ptr> errors(cols);
  grppi::map(ex, jobs, done, [&](Index c) {
    try {
      if (data.columns[c] < 0 ||
          data.columns[c] >= data.index.block_table.chan_end(block) -
                                 data.index.block_table.chan_start(block))
        throw Error(ErrorCode::selection,
                    "fit column is outside the channel axis");
      const auto row =
          data.index.block_table.chan_start(block) + data.columns[c];
      if (row < data.index.block_table.chan_start(block) ||
          row >= data.index.block_table.chan_end(block) ||
          data.index.chan_axis.chan(row) != data.channels[c])
        throw Error(ErrorCode::selection,
                    "fit channel identity disagrees with the acquisition axis");
      const double input = data.index.chan_axis.f_chan(row);
      Eigen::VectorXd f = signals.frequency_hz.col(c), i = signals.I().col(c),
                      q = signals.Q().col(c);
      Eigen::VectorXd si, sq;
      if (options.use_uncertainty) {
        si = sweep.std_i.col(c);
        sq = sweep.std_q.col(c);
        for (Index r = 0; r < rows; ++r) {
          if (sweep.acquired[r] <= 0)
            throw Error(ErrorCode::input, "received count must be positive");
          si(r) /= std::sqrt(sweep.acquired[r]);
          sq(r) /= std::sqrt(sweep.acquired[r]);
        }
      }
      fits[c] =
          fit_channel({f.data(), static_cast<std::size_t>(rows)},
                      {i.data(), static_cast<std::size_t>(rows)},
                      {q.data(), static_cast<std::size_t>(rows)}, input,
                      options, {si.data(), static_cast<std::size_t>(si.size())},
                      {sq.data(), static_cast<std::size_t>(sq.size())});
    } catch (...) {
      errors[c] = std::current_exception();
    }
    return c;
  });
  for (auto error : errors)
    if (error)
      std::rethrow_exception(error);
  if (fits.empty())
    throw Error(ErrorCode::selection, "fit requires at least one channel");
  cal.model = fits.front().model;
  cal.parameters.resize(cols, cal.model.parameters.size());
  for (Index c = 0; c < cols; ++c) {
    const auto &fitted = fits[c];
    if (fitted.model != cal.model ||
        fitted.parameters.size() != cal.model.parameters.size())
      throw Error(ErrorCode::shape, "channel fit model schemas disagree");
    cal.f_in_hz(c) = fitted.f_in;
    cal.f_out_hz(c) = fitted.f_out;
    cal.fit_flags[c] = fitted.diagnostics.flags;
    result.diagnostics[c] = fitted.diagnostics;
    for (std::size_t p = 0; p < fitted.parameters.size(); ++p)
      cal.parameters(c, p) = fitted.parameters[p];
  }
  return result;
}

Report run(const FitJob &requested) {
  auto job = requested;
  if (job.output.empty())
    job.output = job.sweep.input.stem().string() + ".ecsv";
  tula::logging::scoped_timeit timing("sweep preparation and fitting");
  check_outputs(job);
  validate_fit_options(job.fitting);
  (void)policy(job.execution);
  for (const auto &extra : {job.processed_output, job.legacy_output})
    if (extra) {
      output_path(*extra);
      for (const auto &path : {std::optional{job.output}, job.block_output,
                               job.chan_output, job.probe_output})
        if (path && std::filesystem::weakly_canonical(*path) ==
                        std::filesystem::weakly_canonical(*extra))
          throw Error(ErrorCode::input,
                      "processed and table outputs must be distinct");
    }
  if (job.processed_output && job.legacy_output &&
      std::filesystem::weakly_canonical(*job.processed_output) ==
          std::filesystem::weakly_canonical(*job.legacy_output))
    throw Error(ErrorCode::input,
                "processed and report outputs must be distinct");
  if (job.sweep.grouping != SweepGrouping::frequency)
    throw Error(ErrorCode::input, "fitting requires frequency grouping");
  auto p = prepare_sweep_job(job.sweep);
  auto fitted = SweepFitter(job.fitting, job.execution)(p.reduced);
  fitted.model_params.accumlen = p.info.accumlen;
  fitted.model_params.source = p.info.source;
  // Publish the acquisition handoff last: optional diagnostics must succeed
  // before the controller can observe a completed tune report.
  if (job.processed_output)
    io::write_sweep(*job.processed_output, p.info, p.reduced, &p.status);
  if (job.legacy_output)
    io::write_fit_ecsv(*job.legacy_output, p.info, fitted, job.fitting,
                       p.status, true);
  DataProdOutput products(
      {job.output, job.block_output, job.chan_output, job.probe_output});
  products(p.info, fitted, job.fitting, p.status, p.reduced.index);
  const auto good = std::count(fitted.model_params.fit_flags.begin(),
                               fitted.model_params.fit_flags.end(), 0u);
  spdlog::info("wrote {}: {} tones, {} without fit flags, model {}",
               job.output.string(), fitted.model_params.channels.size(), good,
               fitted.model_params.model.name);
  return report(p);
}
} // namespace kids::reduce
