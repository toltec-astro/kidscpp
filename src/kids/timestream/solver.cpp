#include <kids/io/toltec.h>
#include "../io/model_schema_detail.h"
#include <kids/timestream/solver.h>
#include <kids/timestream/solver_psd.h>
#include <numeric>
#include <tula/grppi.h>

namespace kids {
namespace {
double number(const TimeStreamSolver::Config &config, const char *key) {
    return std::visit(
        [&](const auto &value) -> double {
            using T = std::decay_t<decltype(value)>;
            if constexpr (std::is_arithmetic_v<T> && !std::is_same_v<T, bool>) {
                return static_cast<double>(value);
            } else {
                throw reduce::Error(reduce::ErrorCode::input,
                                       "expected numeric configuration field: " + std::string(key));
            }
        },
        config.at(key));
}
} // namespace
TimeStreamSolver::TimeStreamSolver(const Config &config_) : config(config_) {}

TimeStreamSolverResult TimeStreamSolver::operator()(const RawTimeStreamData &data,
                                                    const Config &override) const {
    namespace kr = reduce;
    Config options{config};
    options.update(override);
    if (options.has("fitreportdir")) {
        throw kr::Error(
            kr::ErrorCode::input,
            "fitreportdir discovery was removed: resolve an exact fitreportfile in the caller");
    }
    const auto ntimes = data.is().rows(), ntones = data.is().cols();
    std::vector<kr::Index> channels(ntones);
    std::iota(channels.begin(), channels.end(), 0);
    kr::ModelParamsTable cal;
    if (options.has("fitreportfile") && options.has("model_params_nc"))
        throw kr::Error(kr::ErrorCode::input, "choose ECSV or native acquisition model parameters");
    if (options.has("model_params_nc")) {
        const auto source = options.get_typed<std::string>("model_params_nc");
        const auto stubs = options.has("stubs")
            ? io::resolve_stubs(YAML::Load(options.get_typed<std::string>("stubs")), source)
            : std::vector<io::AcquisitionStub>{};
        cal = io::read_model_params_header(source, 0, stubs);
    } else if (options.has("fitreportfile")) {
        std::string order =
            options.has("calibration_order") ? options.get_str("calibration_order") : "channel_id";
        if (order != "channel_id" && order != "input") {
            throw kr::Error(kr::ErrorCode::selection,
                            "calibration_order must be channel_id or input");
        }
        cal = io::read_model_params_ecsv(options.get_typed<std::string>("fitreportfile"),
                                        order == "input" ? std::span<const kr::Index>{channels}
                                                         : std::span<const kr::Index>{});
    } else if (data.meta.has("model_params_nc")) {
        cal = io::read_model_params_header(data.meta.get_typed<std::string>("model_params_nc"),0);
    } else {
        cal.channels = channels;
        cal.source = "input-header";
        const auto &axis = data.wcs.tone_axis;
        const auto &names = axis.row_labels.labels();
        auto row = [&](std::string_view name) {
            auto it = std::find(names.begin(), names.end(), name);
            if (it == names.end() || std::count(names.begin(), names.end(), name) != 1) {
                throw kr::Error(kr::ErrorCode::model_params,
                                "missing or duplicate calibration field: " + std::string(name));
            }
            return axis.data.row(std::distance(names.begin(), it));
        };
        if (axis.data.cols() != ntones ||
            axis.data.rows() != static_cast<Eigen::Index>(names.size())) {
            throw kr::Error(kr::ErrorCode::shape, "tone axis does not match input channels");
        }
        cal.f_in_hz = row("f_in").transpose();
        if (std::find(names.begin(), names.end(), "f_out") != names.end())
            cal.f_out_hz = row("f_out").transpose();
        if (std::find(names.begin(), names.end(), "flag") != names.end()) {
            for (Eigen::Index c = 0; c < ntones; ++c) {
                const auto value = row("flag")(c);
                if (!std::isfinite(value) || value < 0 || std::trunc(value) != value ||
                    value > std::numeric_limits<std::uint32_t>::max())
                    throw kr::Error(kr::ErrorCode::model_params, "invalid header fit flag");
                cal.fit_flags.push_back(static_cast<std::uint32_t>(value));
            }
        }
        cal.model = data.meta.has("model_schema")
                        ? io::detail::read_model_schema(YAML::Load(data.meta.get_typed<std::string>("model_schema")))
                        : kr::S21WithGainLinTrend::schema(); // legacy data-model adapter
        cal.parameters.resize(ntones, cal.model.parameters.size());
        for (std::size_t p = 0; p < cal.model.parameters.size(); ++p) {
            cal.parameters.col(p) = row(cal.model.parameters[p].name).transpose();
        }
    }
    if (options.has("calibration_accumlen")) {
        double value = number(options, "calibration_accumlen");
        if (cal.accumlen && *cal.accumlen != value) {
            throw kr::Error(kr::ErrorCode::normalization,
                            "conflicting calibration accumulation lengths");
        }
        cal.accumlen = value;
    }
    auto prepared = kr::TimeStreamSolver(cal, channels);
    double norm;
    if (options.has("normalization")) {
        norm = number(options, "normalization");
    } else {
        if (!cal.accumlen) {
            throw kr::Error(kr::ErrorCode::normalization,
                            "supply calibration_accumlen or explicit normalization");
        }
        norm = kr::iq_normalization(number(data.meta, "accumlen"), *cal.accumlen);
    }
    if (data.qs().rows() != ntimes || data.qs().cols() != ntones || !std::isfinite(norm) ||
        norm <= 0) {
        throw kr::Error(kr::ErrorCode::input, "invalid I/Q shape or normalization");
    }
    const auto acceptance=kr::parse_sample_acceptance(options.has("sample_acceptance")
        ? options.get_str("sample_acceptance") : "physical");
    auto ex = tula::grppi_utils::dyn_ex(options.has("exmode") ? options.get_str("exmode") : "seq");
    TimeStreamSolverResult result(data);
    result.calibration = prepared.model_params();
    result.calibration_flags = prepared.flags();
    result.extra_output = options.has("extra_output") && options.get_typed<bool>("extra_output");
    result.data_out.xs.data.resize(ntimes, ntones);
    result.data_out.rs.data.resize(ntimes, ntones);
    result.flags.resize(ntimes, ntones);
    result.fs = prepared.model_params().f_in_hz;
    if (result.extra_output) {
        result.its.resize(ntimes, ntones);
        result.qts.resize(ntimes, ntones);
        result.phs.resize(ntimes, ntones);
    }
    std::vector<Eigen::Index> chunks;
    for (Eigen::Index s = 0; s < ntimes; s += std::min(Eigen::Index{4880}, ntimes - s)) {
        chunks.push_back(s);
    }
    std::vector<std::exception_ptr> errors(chunks.size());
    std::vector<std::size_t> jobs(chunks.size()), done(chunks.size());
    std::iota(jobs.begin(), jobs.end(), 0);
    grppi::map(ex, jobs, done, [&](std::size_t job) {
        try {
            auto start = chunks[job], count = std::min(Eigen::Index{4880}, ntimes - start);
            kr::SolveWorkspace w;
            kr::solve_into(data.is().middleRows(start, count), data.qs().middleRows(start, count),
                           prepared, norm, result.data_out.xs.data.middleRows(start, count),
                           result.data_out.rs.data.middleRows(start, count),
                           result.flags.middleRows(start, count), w, acceptance);
            if (result.extra_output) {
                result.its.middleRows(start, count) = w.u;
                result.qts.middleRows(start, count) = w.v;
                result.phs.middleRows(start, count) =
                    data.qs()
                        .middleRows(start, count)
                        .binaryExpr(data.is().middleRows(start, count),
                                    [](double q, double i) { return std::atan2(q, i); });
            }
        } catch (...) {
            errors[job] = std::current_exception();
        }
        return job;
    });
    for (auto error : errors) {
        if (error) {
            std::rethrow_exception(error);
        }
    }
    if (result.extra_output && ntimes > 0 && ntones > 0) {
        const auto fsmp = number(data.meta, "fsmp");
        const Eigen::Index nfft = std::min(Eigen::Index{2048}, ntimes) / 2 * 2;
        if (nfft < 2 || !std::isfinite(fsmp) || fsmp <= 0) {
            throw kr::Error(
                kr::ErrorCode::input,
                "PSD requires at least two samples and positive finite sample frequency");
        }
        auto [npts, nfs, df] = ::internal::fftstat(nfft, fsmp);
        result.psd_fbins = ::internal::fftfs(npts, nfs, df);
        for (auto *m :
             {&result.is_psd, &result.qs_psd, &result.phs_psd, &result.xs_psd, &result.rs_psd}) {
            m->resize(nfs, ntones);
        }
        std::vector<Eigen::Index> tones(ntones), completed(ntones);
        std::iota(tones.begin(), tones.end(), 0);
        std::vector<std::exception_ptr> psd_errors(ntones);
        grppi::map(ex, tones, completed, [&](Eigen::Index c) {
            try {
                ::internal::welch(data.is().col(c), result.is_psd.col(c), fsmp, nfft);
                ::internal::welch(data.qs().col(c), result.qs_psd.col(c), fsmp, nfft);
                ::internal::welch(result.phs.col(c), result.phs_psd.col(c), fsmp, nfft);
                ::internal::welch(result.data_out.xs().col(c), result.xs_psd.col(c), fsmp, nfft);
                ::internal::welch(result.data_out.rs().col(c), result.rs_psd.col(c), fsmp, nfft);
            } catch (...) {
                psd_errors[c] = std::current_exception();
            }
            return c;
        });
        for (auto error : psd_errors) {
            if (error) {
                std::rethrow_exception(error);
            }
        }
    }
    // A packet counter discontinuity starts a new sequence at the sweep anchor.
    // Counter subtraction is unsigned so the hardware rollover stays contiguous.
    std::vector<bool> reset(ntimes, false);
    const auto &time = data.wcs.time_axis;
    const auto &labels = time.col_labels.labels();
    auto packet = std::find(labels.begin(), labels.end(), "packet_count");
    if (packet != labels.end() && time.data.rows() == ntimes) {
        const auto column = std::distance(labels.begin(), packet);
        const auto step = data.meta.get_typed<int>("sample_slice_step", 1);
        for (Eigen::Index k=1; k<ntimes; ++k)
            reset[k] = static_cast<std::uint32_t>(time.data(k,column)) -
                       static_cast<std::uint32_t>(time.data(k-1,column)) !=
                       static_cast<std::uint32_t>(step);
    }
    const double state_step_max = options.has("joint_state_step_max")
        ? number(options, "joint_state_step_max") : .25;
    // A channel-indexed consumer cannot use joint component outputs without
    // an explicit component-to-detector binding. Preserve all calibration and
    // flags while avoiding calculations that the caller will discard.
    const bool joint_output = !options.has("joint_output") || options.get_typed<bool>("joint_output");
    const auto requested_groups = options.has("joint_groups")
        ? YAML::Load(options.get_typed<std::string>("joint_groups")).as<std::vector<std::string>>()
        : std::vector<std::string>{};
    if (joint_output && options.has("joint_groups") && requested_groups.empty())
        throw kr::Error(kr::ErrorCode::selection, "Use joint_output=false for no joint groups");
    if (joint_output)
        result.joint = kr::solve_joint_timestream(data.is(), data.qs(), prepared, norm,
                                                nullptr, reset, state_step_max, requested_groups);
    result.data_out.meta = data.meta;
    result.data_out.meta.set("modelspec", prepared.model_params().model.name);
    result.data_out.meta.set("kind", std::string("SolvedTimeStream"));
    result.data_out.meta.set("calibration_source", cal.source);
    result.data_out.meta.set("iq_normalization", norm);
    result.data_out.meta.set("joint_output", joint_output);
    result.data_out.meta.set("sample_acceptance", std::string(acceptance==kr::SampleAcceptance::physical ? "physical" : "numerical"));
    result.data_out.meta.set("joint_branch_selection", std::string("sweep_continuity"));
    result.data_out.meta.set("joint_state_step_max", state_step_max);
    result.data_out.wcs = data.wcs;
    return result;
}
} // namespace kids
