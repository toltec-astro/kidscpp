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
template <class Config> void check_outputs(const Config &config) {
  std::set<std::filesystem::path> paths;
  for (const auto &path : {std::optional{config.output}, config.block_output,
                           config.chan_output, config.probe_output}) {
    if (path) {
      output_path(*path);
      if (!paths.insert(std::filesystem::weakly_canonical(*path)).second) {
        throw Error(ErrorCode::input, "output paths must be distinct");
      }
    }
  }
}
template <class Config>
void write_tables(const Config &config, const io::AcquisitionInfo &info,
                  const BlockIndex &index) {
  for (const auto &[path, table] :
       {std::pair{config.block_output, io::AxisTable::block},
        {config.chan_output, io::AxisTable::chan},
        {config.probe_output, io::AxisTable::probe}}) {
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
                                const ReducedSweep &data) const {
  io::write_sweep(config_.output, info, data, &data.index.status);
  axes(info, data.index);
}
void DataProdOutput::operator()(const io::AcquisitionInfo &info,
                                const SweepFitResult &data,
                                const FitOptions &options,
                                const BlockIndex &index) const {
  axes(info, index);
  io::write_fit_ecsv(config_.output, info, data, options, index.status);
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
  std::vector<std::size_t> indices(chunks.size()), done(chunks.size());
  std::iota(indices.begin(), indices.end(), 0);
  grppi::map(ex, indices, done, [&](std::size_t index) {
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
  out.joint = solve_joint_timestream(i, q, cal, norm);
  return out;
}

Report run(const SolveConfig &config) {
  tula::logging::scoped_timeit timing("timestream reduction");
  spdlog::info("reading {}", config.input.string());
  (void)policy(config.execution);
  check_outputs(config);
  if (config.model_params_file && config.model_params_block) {
    throw Error(ErrorCode::input,
                "model_params block applies only to the header");
  }
  if (!config.model_params_file && config.positional_model_params) {
    throw Error(ErrorCode::input, "positional alignment applies only to ECSV");
  }
  if (config.model_params_file && !config.stubs.empty())
    throw Error(ErrorCode::input, "choose ECSV model parameters or acquisition stubs, not both");
  io::ToltecAcquisition acquisition(config.input, config.stubs);
  const auto &info = acquisition.info();
  const auto identified = BlockIdentify({.tone_block = config.tone_block})(acquisition);
  const auto &index = identified.index();
  auto blocks = config.blocks;
  if (blocks.empty()) {
    for (Index b = 0; b < index.block_table.size(); ++b)
      if (index.block_table.data_kind(b) == 8) blocks.push_back(b);
  }
  if (blocks.size() != 1)
    throw Error(ErrorCode::selection, "solve requires one timestream block; select with --blocks");
  (void)select_blocks(index, blocks);
  const auto block = blocks.front();
  const auto selected_block = identified.at(block);
  const auto selected = index.block_table[block];
  if (selected.data_kind != 8)
    throw Error(ErrorCode::selection, "solve requires a timestream block");
  auto channels = config.channels.empty() ? info.channels : config.channels;
  (void)select_channels(info.channels, channels);
  auto range = config.samples.value_or(selected.samples);
  if (range.begin < selected.samples.begin || range.end < range.begin ||
      range.end > selected.samples.end) {
    throw Error(ErrorCode::selection, "sample range is outside the selected block");
  }
  auto model_params = config.model_params_file
                          ? io::read_model_params_ecsv(
                                *config.model_params_file,
                                config.positional_model_params
                                    ? std::span<const Index>{info.channels}
                                    : std::span<const Index>{})
                          : selected_block.model_params(config.model_params_block);
  if (config.model_params_file)
    model_params = selected_block.bind_model_params(std::move(model_params));
  if (config.model_params_accumlen) {
    if (model_params.accumlen &&
        *model_params.accumlen != *config.model_params_accumlen) {
      throw Error(
          ErrorCode::normalization,
          "supplied accumulation length conflicts with model_params metadata");
    }
    model_params.accumlen = config.model_params_accumlen;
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
  if (config.normalization) {
    norm = *config.normalization;
  } else {
    if (!info.accumlen || !model_params.accumlen) {
      throw Error(ErrorCode::normalization,
                  "normalization requires data and model_params accumulation "
                  "lengths; supply "
                  "--model_params_accumlen or --normalization");
    }
    norm = iq_normalization(*info.accumlen, *model_params.accumlen);
  }
  spdlog::info("block={} model_params={} normalization={} execution={} threads={}",
               block, model_params.source, norm, config.execution.mode,
               config.execution.threads);
  spdlog::info("indexed {} blocks, {} probes, {} channel entries",
               index.block_table.size(), index.probe_axis.size(),
               index.chan_axis.size());
  DataProdOutput products(
      {config.output, config.block_output, config.chan_output, config.probe_output});
  auto output = products.timestream(info, prepared, range, norm, index);
  if (config.execution.chunk_samples >
      std::numeric_limits<Index>::max() / config.execution.threads) {
    throw Error(ErrorCode::input, "execution batch size overflows");
  }
  const auto batch = config.execution.chunk_samples * config.execution.threads;
  for (auto start = range.begin; start < range.end;) {
    const auto stop = start + std::min(batch, range.end - start);
    auto data = selected_block.read(channels, SampleRange{start, stop});
    auto result =
        TimestreamReduce({norm, config.execution})(data, prepared);
    output.append(start, result, data.time);
    spdlog::debug("solved samples [{}, {})", start, stop);
    start = stop;
  }
  output.finish();
  products.axes(info, index);
  spdlog::info("wrote solved timestream {}", config.output.string());
  return {static_cast<std::size_t>(range.size()), channels.size(),
          static_cast<std::size_t>(index.block_table.size()),
          static_cast<std::size_t>(index.probe_axis.size())};
}

namespace {
struct SweepPreparation {
  io::AcquisitionInfo info;
  ReducedSweep reduced;
  Index samples_read;
};
SweepPreparation prepare_sweep(const SweepInput &config) {
  spdlog::info("reading {}", config.input.string());
  if (config.indexing.sample_origin != 0) {
    throw Error(ErrorCode::selection,
                "file sweep indexing starts at sample zero");
  }
  io::ToltecAcquisition acquisition(config.input);
  const auto &info = acquisition.info();
  const auto identified = BlockIdentify(
      {.indexing = config.indexing,
       .explicit_blocks = config.explicit_blocks,
       .completion = {
           config.completed_through, !config.rolling && !config.completed_through,
           config.accept_sweep_heuristic, config.sweep_completion_fraction}})(acquisition);
  const auto &index = identified.index();
  const auto &status = identified.status();
  spdlog::info("indexed {} blocks, {} probes, {} channel entries",
               index.block_table.size(), index.probe_axis.size(),
               index.chan_axis.size());
  if (config.all_blocks && !config.blocks.empty())
    throw Error(ErrorCode::selection,
                "all_blocks and explicit blocks are mutually exclusive");
  auto blocks = config.blocks;
  if (blocks.empty()) {
    for (const auto &block : status.blocks) {
      if (!(block.data_kind & 7))
        continue;
      if (config.all_blocks)
        blocks.push_back(block.block);
      else if (block.complete())
        blocks = {block.block};
    }
    if (blocks.empty())
      throw Error(ErrorCode::selection,
                  config.all_blocks ? "no acquired sweep block in this acquisition"
                                 : "no completed sweep block in this acquisition");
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
                   config.sweep_completion_fraction);
  // Bind samples, selection and axes once. Unselected ongoing tails are not read.
  auto data = identified.read_blocks(blocks, config.channels);
  auto result = SweepReduce{}(data);
  return {info, std::move(result), data.samples.size()};
}
Report report(const SweepPreparation &p) {
  return {static_cast<std::size_t>(p.samples_read), p.reduced.channels.size(),
          static_cast<std::size_t>(p.reduced.index.block_table.size()),
          static_cast<std::size_t>(p.reduced.index.probe_axis.size())};
}
} // namespace
Report run(const SweepConfig &config) {
  tula::logging::scoped_timeit timing("sweep reduction");
  check_outputs(config);
  const auto p = prepare_sweep(config.sweep);
  DataProdOutput({config.output, config.block_output, config.chan_output,
                  config.probe_output})(p.info, p.reduced);
  spdlog::info("wrote reduced sweep {}", config.output.string());
  return report(p);
}

SweepFitResult fit(const ReducedSweep &sweep, const FitOptions &options,
                   const Execution &execution) {
  validate_fit_options(options);
  auto ex = policy(execution);
  const auto &data = sweep;
  const auto signals = sweep.view();
  validate_index(data.index);
  if (data.channels.empty() ||
      select_channels(data.input_channels, data.channels) != data.columns)
    throw Error(
        ErrorCode::selection,
        "fit requires a sweep with valid channel mapping");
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
  std::vector<Index> indices(cols), done(cols);
  std::iota(indices.begin(), indices.end(), Index{0});
  std::vector<std::exception_ptr> errors(cols);
  grppi::map(ex, indices, done, [&](Index c) {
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

Report run(const FitConfig &requested) {
  auto config = requested;
  if (config.output.empty())
    config.output = config.sweep.input.stem().string() + ".ecsv";
  tula::logging::scoped_timeit timing("sweep preparation and fitting");
  check_outputs(config);
  validate_fit_options(config.fitting);
  (void)policy(config.execution);
  for (const auto &extra : {config.processed_output, config.legacy_output})
    if (extra) {
      output_path(*extra);
      for (const auto &path : {std::optional{config.output}, config.block_output,
                               config.chan_output, config.probe_output})
        if (path && std::filesystem::weakly_canonical(*path) ==
                        std::filesystem::weakly_canonical(*extra))
          throw Error(ErrorCode::input,
                      "processed and table outputs must be distinct");
    }
  if (config.processed_output && config.legacy_output &&
      std::filesystem::weakly_canonical(*config.processed_output) ==
          std::filesystem::weakly_canonical(*config.legacy_output))
    throw Error(ErrorCode::input,
                "processed and report outputs must be distinct");
  auto p = prepare_sweep(config.sweep);
  auto fitted = SweepFitter(config.fitting, config.execution)(p.reduced);
  fitted.model_params.accumlen = p.info.accumlen;
  fitted.model_params.source = p.info.source;
  // Publish the acquisition handoff last: optional diagnostics must succeed
  // before the controller can observe a completed tune report.
  if (config.processed_output)
    io::write_sweep(*config.processed_output, p.info, p.reduced, &p.reduced.index.status);
  if (config.legacy_output)
    io::write_fit_ecsv(*config.legacy_output, p.info, fitted, config.fitting,
                       p.reduced.index.status, true);
  DataProdOutput products(
      {config.output, config.block_output, config.chan_output, config.probe_output});
  products(p.info, fitted, config.fitting, p.reduced.index);
  const auto good = std::count(fitted.model_params.fit_flags.begin(),
                               fitted.model_params.fit_flags.end(), 0u);
  spdlog::info("wrote {}: {} tones, {} without fit flags, model {}",
               config.output.string(), fitted.model_params.channels.size(), good,
               fitted.model_params.model.name);
  return report(p);
}
} // namespace kids::reduce
