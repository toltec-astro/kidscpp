#include <exception>
#include <kids/reduction/workflow.h>
#include <limits>
#include <set>
#include <tula/grppi.h>
#include <tula/logging.h>

namespace kids::workflow {
using namespace reduction;
namespace {
template <class E> grppi::dynamic_execution parallel(int threads) {
    if constexpr (grppi::is_supported<E>()) {
        return grppi::dynamic_execution{E{threads}};
    } else {
        throw Error(ErrorCode::input, "requested GrPPI execution backend is not compiled in");
    }
}
grppi::dynamic_execution policy(const Execution &e) {
    if (e.threads <= 0 || e.chunk_samples <= 0) {
        throw Error(ErrorCode::input, "thread count and chunk size must be positive");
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
    const auto parent = path.has_parent_path() ? path.parent_path() : std::filesystem::path{"."};
    if (!std::filesystem::is_directory(parent)) {
        throw Error(ErrorCode::input, "output directory does not exist: " + parent.string());
    }
}
template <class Job> void check_outputs(const Job &job) {
    std::set<std::filesystem::path> paths;
    for (const auto &path :
         {std::optional{job.output}, job.block_output, job.chan_output, job.probe_output}) {
        if (path) {
            output_path(*path);
            if (!paths.insert(std::filesystem::weakly_canonical(*path)).second) {
                throw Error(ErrorCode::input, "output paths must be distinct");
            }
        }
    }
}
template <class Job>
void write_tables(const Job &job, const io::AcquisitionInfo &info, const AcquisitionIndex &index) {
    for (const auto &[path, table] : {std::pair{job.block_output, io::AxisTable::block},
                                      {job.chan_output, io::AxisTable::chan},
                                      {job.probe_output, io::AxisTable::probe}}) {
        if (path) {
            io::write_axis_ecsv(*path, info, index, table);
            spdlog::info("wrote axis table {}", path->string());
        }
    }
}
} // namespace

SolvedTimeStream solve(Samples i, Samples q, const PreparedCalibration &cal, double norm,
                       const Execution &e) {
    auto ex = policy(e);
    if (i.rows() != q.rows() || i.cols() != q.cols() || i.cols() != cal.channels()) {
        throw Error(ErrorCode::shape, "invalid input shapes for parallel solve");
    }
    if (e.mode == "seq" || i.rows() <= e.chunk_samples) {
        return solve_timestream(i, q, cal, norm);
    }
    SolvedTimeStream out{Matrix(i.rows(), i.cols()), Matrix(i.rows(), i.cols()),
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
    if (job.calibration_file && job.calibration_block) {
        throw Error(ErrorCode::input, "calibration block applies only to the header");
    }
    if (!job.calibration_file && job.positional_calibration) {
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
    auto calibration = job.calibration_file
                           ? io::read_calibration_ecsv(*job.calibration_file,
                                                       job.positional_calibration
                                                           ? std::span<const Index>{info.channels}
                                                           : std::span<const Index>{})
                           : input.header_calibration(job.calibration_block);
    if (job.calibration_accumlen) {
        if (calibration.accumlen && *calibration.accumlen != *job.calibration_accumlen) {
            throw Error(ErrorCode::normalization,
                        "supplied accumulation length conflicts with calibration metadata");
        }
        calibration.accumlen = job.calibration_accumlen;
    }
    auto prepared = prepare_calibration(calibration, channels);
    const auto unusable = prepared.flags().unaryExpr([](auto f) { return (f & unusable_model) != 0; }).count();
    if (unusable)
        spdlog::warn("retaining {} unusable calibration channels as flagged NaN", unusable);
    double norm;
    if (job.normalization) {
        norm = *job.normalization;
    } else {
        if (!info.accumlen || !calibration.accumlen) {
            throw Error(ErrorCode::normalization,
                        "normalization requires data and calibration accumulation "
                        "lengths; supply "
                        "--calibration-accumlen or --normalization");
        }
        norm = iq_normalization(*info.accumlen, *calibration.accumlen);
    }
    auto index = input.index({}, {}, job.tone_block);
    spdlog::info("calibration={} normalization={} execution={} threads={}", calibration.source,
                 norm, job.execution.mode, job.execution.threads);
    spdlog::info("indexed {} blocks, {} probes, {} channel entries", index.block_table.size(),
                 index.probe_axis.size(), index.chan_axis.size());
    io::TimeStreamWriter output(job.output, info, prepared, range, norm, &index);
    if (job.execution.chunk_samples > std::numeric_limits<Index>::max() / job.execution.threads) {
        throw Error(ErrorCode::input, "execution batch size overflows");
    }
    const auto batch = job.execution.chunk_samples * job.execution.threads;
    for (auto start = range.begin; start < range.end;) {
        const auto stop = start + std::min(batch, range.end - start);
        auto data = input.read({start, stop}, channels);
        auto result = solve(data.i, data.q, prepared, norm, job.execution);
        output.append(start, result, data.time);
        spdlog::debug("solved samples [{}, {})", start, stop);
        start = stop;
    }
    output.finish();
    write_tables(job, info, index);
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
SweepPreparation prepare_sweep_job(const SweepJob &job) {
    spdlog::info("reading {}", job.input.string());
    if (job.indexing.sample_origin != 0) {
        throw Error(ErrorCode::selection, "file sweep indexing starts at sample zero");
    }
    io::ToltecReader input(job.input);
    const auto &info = input.info();
    const auto acquisition = input.inspect({.indexing = job.indexing,
        .explicit_blocks = job.explicit_blocks,
        .completion = {job.completed_through, !job.rolling && !job.completed_through,
                       job.accept_sweep_heuristic, job.sweep_completion_fraction}});
    const auto &index = acquisition.index;
    const auto &status = acquisition.status;
    spdlog::info("indexed {} blocks, {} probes, {} channel entries", index.block_table.size(),
                 index.probe_axis.size(), index.chan_axis.size());
    if (job.all_blocks && !job.blocks.empty())
        throw Error(ErrorCode::selection, "all_blocks and explicit blocks are mutually exclusive");
    auto blocks = job.blocks;
    if (blocks.empty()) {
        for (const auto &block : status.blocks) {
            if (!(block.data_kind & 7)) continue;
            if (job.all_blocks) blocks.push_back(block.block);
            else if (block.complete()) blocks = {block.block};
        }
        if (blocks.empty())
            throw Error(ErrorCode::selection, job.all_blocks ? "no acquired sweep block in this snapshot"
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
                     status.packet_check->missing_packet_ids, status.packet_check->duplicates,
                     status.packet_check->backwards);
    for (auto b : blocks)
        if (b >= 0 && b < static_cast<Index>(status.blocks.size()) &&
            status.blocks[b].completion == CompletionSource::sample_coverage_heuristic)
            spdlog::info("block {} selected using the {} sweep coverage heuristic", b, job.sweep_completion_fraction);
    auto plan = prepare_sweep(index, info.channels, job.channels, blocks, job.grouping);
    if (plan.bins.empty()) throw Error(ErrorCode::selection, "no acquired sweep samples");
    SampleRange window{info.samples, 0};
    for (const auto &bin : plan.bins) {
        if (!(index.block_table.data_kind(bin.block) & 7))
            throw Error(ErrorCode::selection, "selected block is not a sweep");
        for (auto span : bin.spans) {
            window.begin = std::min(window.begin, span.begin);
            window.end = std::max(window.end, span.end);
        }
    }
    // Block-major concatenation in the channel table is already a contiguous
    // (block, channel) Eigen view; do not read or reconstruct the header again.
    const Eigen::Map<const Matrix> tones(index.chan_axis.f_tone.data(), index.block_table.size(),
                                         info.channels.size());
    // An ongoing tail is never read just to reduce an earlier completed block.
    auto data = input.read(window);
    auto result =
        reduce_sweep(data.i, data.q, plan, tones, info.lo_center_hz, job.uncertainty, window);
    return {info, std::move(result), status, window.size()};
}
Report report(const SweepPreparation &p) {
    return {static_cast<std::size_t>(p.samples_read), p.reduced.plan.channels.size(),
            static_cast<std::size_t>(p.reduced.plan.index.block_table.size()),
            static_cast<std::size_t>(p.reduced.plan.index.probe_axis.size())};
}
} // namespace
Report run(const SweepJob &job) {
    tula::logging::scoped_timeit timing("sweep reduction");
    check_outputs(job);
    const auto p = prepare_sweep_job(job);
    io::write_sweep(job.output, p.info, p.reduced, &p.status);
    write_tables(job, p.info, p.reduced.plan.index);
    spdlog::info("wrote reduced sweep {}", job.output.string());
    return report(p);
}

FittedSweep fit(const ReducedSweep &sweep, const FitOptions &options, const Execution &execution) {
    validate_fit_options(options);
    auto ex = policy(execution);
    const auto &plan = sweep.plan;
    validate_index(plan.index);
    if (plan.grouping != SweepGrouping::frequency || plan.channels.empty() ||
        select_channels(plan.input_channels, plan.channels) != plan.columns)
        throw Error(ErrorCode::selection,
                    "fit requires a frequency-grouped plan with valid channel mapping");
    if (plan.bins.empty())
        throw Error(ErrorCode::selection, "cannot fit an empty sweep");
    const auto block = plan.bins.front().block;
    if (block < 0 || block >= plan.index.block_table.size())
        throw Error(ErrorCode::selection, "fit block is outside the acquisition index");
    for (const auto &bin : plan.bins)
        if (bin.block != block)
            throw Error(ErrorCode::selection, "a tune report requires exactly one sweep block");
    const Index rows = plan.bins.size(), cols = plan.channels.size();
    for (const auto *array : {&sweep.i, &sweep.q, &sweep.frequency_hz})
        if (array->rows() != rows || array->cols() != cols)
            throw Error(ErrorCode::shape, "fit sweep arrays do not match the plan");
    if (options.use_uncertainty &&
        (sweep.std_i.rows() != rows || sweep.std_q.rows() != rows || sweep.std_i.cols() != cols ||
         sweep.std_q.cols() != cols || sweep.acquired.size() != static_cast<std::size_t>(rows)))
        throw Error(ErrorCode::shape, "fit requires reduced uncertainties and received counts");
    if (plan.columns.size() != plan.channels.size() || plan.index.chan_axis.size() == 0)
        throw Error(ErrorCode::shape,
                    "fit requires the original channel axis and selected columns");
    FittedSweep result;
    result.block = block;
    auto &cal = result.calibration;
    cal.channels = plan.channels;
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
            if (plan.columns[c] < 0 ||
                plan.columns[c] >= plan.index.block_table.chan_end(block) -
                                       plan.index.block_table.chan_start(block))
                throw Error(ErrorCode::selection, "fit column is outside the channel axis");
            const auto row = plan.index.block_table.chan_start(block) + plan.columns[c];
            if (row < plan.index.block_table.chan_start(block) ||
                row >= plan.index.block_table.chan_end(block) ||
                plan.index.chan_axis.chan(row) != plan.channels[c])
                throw Error(ErrorCode::selection,
                            "fit channel identity disagrees with the acquisition axis");
            const double input = plan.index.chan_axis.f_chan(row);
            Eigen::VectorXd f = sweep.frequency_hz.col(c), i = sweep.i.col(c), q = sweep.q.col(c);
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
            fits[c] = fit_channel({f.data(), static_cast<std::size_t>(rows)},
                                  {i.data(), static_cast<std::size_t>(rows)},
                                  {q.data(), static_cast<std::size_t>(rows)}, input, options,
                                  {si.data(), static_cast<std::size_t>(si.size())},
                                  {sq.data(), static_cast<std::size_t>(sq.size())});
        } catch (...) {
            errors[c] = std::current_exception();
        }
        return c;
    });
    for (auto error : errors)
        if (error)
            std::rethrow_exception(error);
    if (fits.empty()) throw Error(ErrorCode::selection, "fit requires at least one channel");
    cal.model = fits.front().model;
    cal.parameters.resize(cols, cal.model.parameters.size());
    for (Index c = 0; c < cols; ++c) {
        const auto &fitted = fits[c];
        if (fitted.model != cal.model || fitted.parameters.size() != cal.model.parameters.size())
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
    if (job.sweep.output.empty())
        job.sweep.output = job.sweep.input.stem().string() + ".ecsv";
    tula::logging::scoped_timeit timing("sweep preparation and fitting");
    check_outputs(job.sweep);
    validate_fit_options(job.fitting);
    (void)policy(job.execution);
    for (const auto &extra : {job.processed_output, job.legacy_output})
        if (extra) {
            output_path(*extra);
            for (const auto &path : {std::optional{job.sweep.output}, job.sweep.block_output,
                                     job.sweep.chan_output, job.sweep.probe_output})
                if (path && std::filesystem::weakly_canonical(*path) ==
                                std::filesystem::weakly_canonical(*extra))
                    throw Error(ErrorCode::input, "processed and table outputs must be distinct");
        }
    if (job.processed_output && job.legacy_output &&
        std::filesystem::weakly_canonical(*job.processed_output) ==
            std::filesystem::weakly_canonical(*job.legacy_output))
        throw Error(ErrorCode::input, "processed and report outputs must be distinct");
    if (job.sweep.grouping != SweepGrouping::frequency)
        throw Error(ErrorCode::input, "fitting requires frequency grouping");
    auto p = prepare_sweep_job(job.sweep);
    auto fitted = fit(p.reduced, job.fitting, job.execution);
    fitted.calibration.accumlen = p.info.accumlen;
    fitted.calibration.source = p.info.source;
    // Publish the acquisition handoff last: optional diagnostics must succeed
    // before the controller can observe a completed tune report.
    if (job.processed_output)
        io::write_sweep(*job.processed_output, p.info, p.reduced, &p.status);
    if (job.legacy_output)
        io::write_fit_ecsv(*job.legacy_output, p.info, fitted, job.fitting, p.status, true);
    write_tables(job.sweep, p.info, p.reduced.plan.index);
    io::write_fit_ecsv(job.sweep.output, p.info, fitted, job.fitting, p.status);
    const auto good =
        std::count(fitted.calibration.fit_flags.begin(), fitted.calibration.fit_flags.end(), 0u);
    spdlog::info("wrote {}: {} tones, {} without fit flags, model {}", job.sweep.output.string(),
                 fitted.calibration.channels.size(), good, fitted.calibration.model.name);
    return report(p);
}
} // namespace kids::workflow
