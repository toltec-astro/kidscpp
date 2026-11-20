#include <CLI/CLI.hpp>
#include <chrono>
#include <iostream>
#include <kids/config.h>
#include <kids/reduce/workflow.h>
#include <set>
#include <spdlog/sinks/stdout_color_sinks.h>
#include <tula/logging.h>
#include <yaml-cpp/yaml.h>

namespace kw = kids::reduce;
namespace kr = kids::reduce;
namespace {
void keys(const YAML::Node &node, std::initializer_list<std::string_view> allowed) {
    if (!node.IsMap()) {
        throw std::invalid_argument("config sections must be mappings");
    }
    std::set<std::string> seen;
    for (const auto &entry : node) {
        auto key = entry.first.as<std::string>();
        if (!seen.insert(key).second ||
            std::find(allowed.begin(), allowed.end(), key) == allowed.end()) {
            throw std::invalid_argument("unknown or duplicate config key: " + key);
        }
    }
}
template <class T> void assign(const YAML::Node &node, const char *key, T &out) {
    if (node[key]) {
        out = node[key].as<T>();
    }
}
template <class T> void assign(const YAML::Node &node, const char *key, std::optional<T> &out) {
    if (node[key]) {
        out = node[key].as<T>();
    }
}
kr::SampleRange range(const std::vector<kr::Index> &v) {
    if (v.size() != 2 || v[0] < 0 || v[1] < v[0]) {
        throw std::invalid_argument("sample range must be [begin, end), with 0 <= begin <= end");
    }
    return {v[0], v[1]};
}
std::string model_kind(const std::string &value) {
    if (value == "gainlintrend" || value == kr::S21WithGainLinTrend::name)
        return std::string(kr::S21WithGainLinTrend::name);
    throw std::invalid_argument("only gainlintrend fitting is supported");
}
kr::FitWindow fit_window(const std::string &value) {
    if (value == "none")
        return kr::FitWindow::none;
    if (value == "boxcar")
        return kr::FitWindow::boxcar;
    if (value == "gauss")
        return kr::FitWindow::gaussian;
    if (value == "lorentz")
        return kr::FitWindow::lorentzian;
    throw std::invalid_argument("unknown fit window: " + value);
}
kr::FitLoss fit_loss(const std::string &value) {
    if (value == "linear")
        return kr::FitLoss::linear;
    if (value == "huber")
        return kr::FitLoss::huber;
    if (value == "cauchy")
        return kr::FitLoss::cauchy;
    throw std::invalid_argument("unknown fit loss: " + value);
}
kw::Report run_config(const std::filesystem::path &path) {
    auto doc = YAML::LoadFile(path.string());
    keys(doc, {"schema", "operation", "input", "output", "model_params", "calibration", "selection", "execution",
               "normalization", "sweep", "tables", "tone_block", "fit", "legacy_output",
               "processed_output", "stubs"});
    if (!doc["schema"] || doc["schema"].as<std::string>() != "kids.reduce/1") {
        throw std::invalid_argument("config schema must be kids.reduce/1");
    }
    auto resolve = [&](const YAML::Node &node) {
        std::filesystem::path p = node.as<std::string>();
        if (p.empty()) {
            throw std::invalid_argument("empty config path");
        }
        return p.is_absolute() ? p : path.parent_path() / p;
    };
    auto tables = [&](auto &config) {
        if (auto node = doc["tables"]) {
            keys(node, {"block", "chan", "probe"});
            if (node["block"])
                config.block_output = resolve(node["block"]);
            if (node["chan"])
                config.chan_output = resolve(node["chan"]);
            if (node["probe"])
                config.probe_output = resolve(node["probe"]);
        }
    };
    if (doc["model_params"] && doc["calibration"])
        throw std::invalid_argument("choose one model_params source");
    if (doc["calibration"]) doc["model_params"] = doc["calibration"];
    const auto operation = doc["operation"].as<std::string>();
    if (operation != "solve" && doc["stubs"])
        throw std::invalid_argument("model stubs currently apply to solve only");
    if (operation != "fit" && (doc["fit"] || doc["legacy_output"] || doc["processed_output"]))
        throw std::invalid_argument(
            "fit settings and additional fit outputs require operation: fit");
    if (operation == "solve") {
        if (doc["sweep"]) {
            throw std::invalid_argument("sweep settings do not apply to solve");
        }
        kw::SolveConfig config;
        config.input = resolve(doc["input"]);
        config.stubs = kids::io::resolve_stubs(doc["stubs"], config.input, path.parent_path());
        config.output = resolve(doc["output"]);
        tables(config);
        assign(doc, "tone_block", config.tone_block);
        if (auto node = doc["model_params"]) {
            keys(node, {"source", "path", "block", "accumlen", "order"});
            auto source = node["source"].as<std::string>();
            if (source == "ecsv") {
                config.model_params_file = resolve(node["path"]);
            } else if (source != "header" || node["path"]) {
                throw std::invalid_argument(
                    "model_params source must be header or ecsv with a path");
            }
            assign(node, "block", config.model_params_block);
            assign(node, "accumlen", config.model_params_accumlen);
            if (node["order"]) {
                auto order = node["order"].as<std::string>();
                if (order != "chan" && order != "channel_id" && order != "input") {
                    throw std::invalid_argument("model_params order must be channel_id or input");
                }
                config.positional_model_params = order == "input";
            }
        }
        if (auto node = doc["selection"]) {
            keys(node, {"channels", "samples", "blocks"});
            assign(node, "channels", config.channels);
            assign(node, "blocks", config.blocks);
            if (node["samples"]) {
                config.samples = range(node["samples"].as<std::vector<kr::Index>>());
            }
        }
        if (auto node = doc["execution"]) {
            keys(node, {"mode", "threads", "chunk_samples"});
            assign(node, "mode", config.execution.mode);
            assign(node, "threads", config.execution.threads);
            assign(node, "chunk_samples", config.execution.chunk_samples);
        }
        assign(doc, "normalization", config.normalization);
        return kw::run(config);
    }
    if (operation == "sweep" || operation == "fit") {
        if (doc["model_params"] || doc["normalization"] ||
            (operation == "sweep" && doc["execution"]) || doc["tone_block"]) {
            throw std::invalid_argument("model_params, normalization and execution settings do not "
                                        "apply to sweep preparation");
        }
        kw::SweepConfig config;
        config.sweep.input = resolve(doc["input"]);
        if (doc["output"])
            config.output = resolve(doc["output"]);
        else if (operation != "fit")
            throw std::invalid_argument("sweep requires output");
        tables(config);
        if (auto node = doc["selection"]) {
            keys(node, {"channels", "blocks", "all_blocks", "rolling", "completed_through",
                        "accept_sweep_heuristic", "sweep_completion_fraction"});
            assign(node, "channels", config.sweep.channels);
            assign(node, "blocks", config.sweep.blocks);
            assign(node, "all_blocks", config.sweep.all_blocks);
            assign(node, "rolling", config.sweep.rolling);
            assign(node, "accept_sweep_heuristic", config.sweep.accept_sweep_heuristic);
            assign(node, "sweep_completion_fraction", config.sweep.sweep_completion_fraction);
            assign(node, "completed_through", config.sweep.completed_through);
        }
        if (auto node = doc["sweep"]) {
            keys(node, {"split_resets", "block_ranges", "probe_output"});
            assign(node, "split_resets", config.sweep.indexing.split_resets);
            if (node["probe_output"]) {
                if (config.probe_output) {
                    throw std::invalid_argument("probe output specified in both tables and sweep");
                }
                config.probe_output = resolve(node["probe_output"]);
            }
            if (node["block_ranges"]) {
                for (const auto &b : node["block_ranges"]) {
                    config.sweep.explicit_blocks.push_back(range(b.as<std::vector<kr::Index>>()));
                }
            }
        }
        if (operation == "sweep")
            return kw::run(config);
        kw::FitConfig fit;
        fit.sweep = std::move(config.sweep);
        fit.output = std::move(config.output);
        fit.block_output = std::move(config.block_output);
        fit.chan_output = std::move(config.chan_output);
        fit.probe_output = std::move(config.probe_output);
        if (doc["legacy_output"])
            fit.legacy_output = resolve(doc["legacy_output"]);
        if (doc["processed_output"])
            fit.processed_output = resolve(doc["processed_output"]);
        if (auto node = doc["execution"]) {
            keys(node, {"mode", "threads"});
            assign(node, "mode", fit.execution.mode);
            assign(node, "threads", fit.execution.threads);
        }
        if (auto node = doc["fit"]) {
            keys(node, {"model", "window", "loss", "window_qr", "qr_min", "qr_max", "loss_scale",
                        "large_offset_widths", "min_gain", "max_iterations", "use_uncertainty"});
            if (node["model"])
                fit.fitting.model = model_kind(node["model"].as<std::string>());
            if (node["window"])
                fit.fitting.window = fit_window(node["window"].as<std::string>());
            if (node["loss"])
                fit.fitting.loss = fit_loss(node["loss"].as<std::string>());
            assign(node, "window_qr", fit.fitting.window_qr);
            assign(node, "qr_min", fit.fitting.qr_min);
            assign(node, "qr_max", fit.fitting.qr_max);
            assign(node, "loss_scale", fit.fitting.loss_scale);
            assign(node, "large_offset_widths", fit.fitting.large_offset_widths);
            assign(node, "min_gain", fit.fitting.min_gain);
            assign(node, "max_iterations", fit.fitting.max_iterations);
            assign(node, "use_uncertainty", fit.fitting.use_uncertainty);
        }
        return kw::run(fit);
    }
    throw std::invalid_argument("config operation must be solve, sweep or fit");
}

void print_status(const std::filesystem::path &path, kr::CompletionEvidence evidence) {
    kids::io::ToltecAcquisition input(path);
    const auto acquisition = input.identify_blocks({.completion = evidence, .include_channel_axis = false});
    std::cout << kids::io::status_yaml(input.info(), acquisition.status()) << '\n';
}
} // namespace

int main(int argc, char **argv) {
    CLI::App app{"Kidscpp native sweep preparation, fitting and timestream solving"};
    app.set_version_flag("--version", KIDSCPP_VERSION);
    app.require_subcommand(1, 1);
    kw::SolveConfig solve;
    kw::SweepConfig sweep;
    kw::FitConfig fit;
    std::string fit_model{"gainlintrend"}, window{"lorentz"}, loss{"cauchy"};
    std::string model_params{"header"}, order{"chan"}, stubs;
    std::vector<kr::Index> samples;
    bool no_reset{false};
    std::string config_file, log_level{"info"};
    std::filesystem::path status_input;
    kr::CompletionEvidence status_evidence;
    app.add_option("--log_level,--log-level", log_level, "Diagnostic logging on stderr")
        ->check(CLI::IsMember({"trace", "debug", "info", "warning", "error", "critical", "off"}));
    auto table_options = [](CLI::App *command, auto &config) {
        command->add_option("--block_output,--block-output", config.block_output, "ECSV block index table");
        command->add_option("--chan_output,--chan-output", config.chan_output, "ECSV channel axis table");
        command->add_option("--probe_output,--probe-output", config.probe_output, "ECSV probe axis table");
    };
    auto *s =
        app.add_subcommand("solve", "Solve timestream I/Q using header or exact ECSV model parameters");
    s->add_option("input", solve.input)->required();
    table_options(s, solve);
    s->add_option("--tone_block,--tone-block", solve.tone_block,
                  "Explicit tone header-slot override for a single acquired block");
    s->add_option("-o,--output", solve.output)->required();
    s->add_option("--model_params,--model-params,--calibration", model_params, "header or an exact ECSV path");
    s->add_option("--model_params_block,--model-params-block,--calibration_block,--calibration-block", solve.model_params_block,
                  "Explicit model header-slot override for the selected input block");
    s->add_option("--model_params_order,--model-params-order,--calibration_order,--calibration-order", order,
                  "chan (or legacy channel_id) or explicit positional order: input")
        ->check(CLI::IsMember({"chan", "channel_id", "input"}));
    s->add_option("--model_params_accumlen,--model-params-accumlen,--calibration_accumlen,--calibration-accumlen", solve.model_params_accumlen,
                  "ModelParamsTable I/Q accumulation length");
    s->add_option("--stubs", stubs, "Ordered YAML list of exact stubs or {path, name, mode} rules");
    s->add_option("--normalization", solve.normalization,
                  "Explicit I/Q divisor; bypasses accumulation-length inference");
    s->add_option("--channels", solve.channels, "Original zero-based channel IDs, in output order")
        ->delimiter(',');
    s->add_option("--blocks", solve.blocks, "One input block ID; default: sole timestream block")
        ->expected(1);
    s->add_option("--samples", samples, "Half-open sample bounds: BEGIN END")->expected(2);
    s->add_option("--execution", solve.execution.mode, "GrPPI backend")
        ->check(CLI::IsMember({"seq", "thr", "omp"}));
    s->add_option("--threads", solve.execution.threads, "Threads per process (default 1)")
        ->check(CLI::PositiveNumber);
    s->add_option("--chunk_samples,--chunk-samples", solve.execution.chunk_samples,
                  "Samples per numerical chunk (default 4096)")
        ->check(CLI::PositiveNumber);
    auto *w = app.add_subcommand("sweep",
                                 "Prepare sweep means, uncertainties, frequencies and probe index");
    w->add_option("input", sweep.sweep.input)->required();
    w->add_option("-o,--output", sweep.output)->required();
    w->add_option("--channels", sweep.sweep.channels)->delimiter(',');
    w->add_option("--blocks", sweep.sweep.blocks, "Explicit block IDs; default: latest completed block")
        ->delimiter(',');
    w->add_flag("--all_blocks,--all-blocks", sweep.sweep.all_blocks, "Reduce all acquired sweep blocks, including ongoing blocks");
    w->add_flag("--rolling", sweep.sweep.rolling, "Leave the unconfirmed tail open; reduce the latest completed sweep");
    w->add_option("--completed_through,--completed-through", sweep.sweep.completed_through,
                  "Exclusive block boundary confirmed by the acquisition caller");
    w->add_flag("--accept_sweep_heuristic,--accept-sweep-heuristic", sweep.sweep.accept_sweep_heuristic,
                "Allow inferred completion from received/expected sample coverage");
    w->add_option("--sweep_completion_fraction,--sweep-completion-fraction", sweep.sweep.sweep_completion_fraction,
                  "Sweep completion estimate threshold (default 0.9)");
    w->add_flag("--no_split_resets,--no-split-resets", no_reset,
                "Treat all samples as one block; explicit boundaries are "
                "available in YAML");
    table_options(w, sweep);
    auto *f = app.add_subcommand("fit", "Reduce the latest completed sweep and write model ECSV");
    f->add_option("input", fit.sweep.input)->required();
    f->add_option("-o,--output", fit.output,
                  "Typed fit ECSV (default: {file_stem}.ecsv in current directory)");
    f->add_option("--legacy_output,--legacy-output", fit.legacy_output, "Optional legacy 14-column ECSV export");
    f->add_option("--processed_output,--processed-output", fit.processed_output, "Reduced sweep NetCDF");
    table_options(f, fit);
    f->add_option("--channels", fit.sweep.channels)->delimiter(',');
    f->add_option("--blocks", fit.sweep.blocks,
                  "One explicit block ID; default: latest completed block")
        ->delimiter(',');
    f->add_flag("--rolling", fit.sweep.rolling);
    f->add_option("--completed_through,--completed-through", fit.sweep.completed_through);
    f->add_flag("--accept_sweep_heuristic,--accept-sweep-heuristic", fit.sweep.accept_sweep_heuristic);
    f->add_option("--sweep_completion_fraction,--sweep-completion-fraction", fit.sweep.sweep_completion_fraction);
    f->add_option("--model", fit_model)
        ->check(CLI::IsMember({"gainlintrend"}));
    f->add_option("--window", window)->check(CLI::IsMember({"none", "boxcar", "gauss", "lorentz"}));
    f->add_option("--loss", loss)->check(CLI::IsMember({"linear", "huber", "cauchy"}));
    f->add_option("--window_qr,--window-qr", fit.fitting.window_qr);
    f->add_option("--qr_min,--qr-min", fit.fitting.qr_min);
    f->add_option("--qr_max,--qr-max", fit.fitting.qr_max);
    f->add_option("--loss_scale,--loss-scale", fit.fitting.loss_scale,
                  "Whole-channel loss scale in physical residual units");
    f->add_option("--large_offset_widths,--large-offset-widths", fit.fitting.large_offset_widths);
    f->add_option("--min_gain,--min-gain", fit.fitting.min_gain);
    f->add_option("--max_iterations,--max-iterations", fit.fitting.max_iterations)->check(CLI::PositiveNumber);
    f->add_flag("--use_uncertainty,--use-uncertainty", fit.fitting.use_uncertainty,
                "Whiten by std/sqrt(received count); excludes invalid errors");
    f->add_option("--execution", fit.execution.mode)->check(CLI::IsMember({"seq", "thr", "omp"}));
    f->add_option("--threads", fit.execution.threads,
                  "GrPPI channel workers; one Ceres thread per channel")
        ->check(CLI::PositiveNumber);
    auto *j = app.add_subcommand(
        "run", "Run a strict kids.reduce/1 YAML config; paths are relative to the config file");
    j->add_option("config", config_file)->required();
    auto *status = app.add_subcommand("status", "Inspect acquisition progress without loading detector I/Q");
    status->add_option("input", status_input)->required();
    status->add_flag("--last_block_complete,--last-block-complete", status_evidence.last_block_complete,
                     "Caller confirms the final acquired block has finished");
    status->add_option("--completed_through,--completed-through", status_evidence.completed_through,
                       "Exclusive block boundary confirmed by the acquisition caller");
    status->add_flag("--accept_sweep_heuristic,--accept-sweep-heuristic", status_evidence.accept_sweep_heuristic,
                     "Allow the coverage estimate to close an unconfirmed sweep tail");
    status->add_option("--sweep_completion_fraction,--sweep-completion-fraction", status_evidence.sweep_completion_fraction,
                       "Sweep completion estimate threshold (default 0.9)");
    try {
        app.parse(argc, argv);
        spdlog::set_default_logger(spdlog::stderr_color_mt("kidscpp"));
        spdlog::set_pattern("[%H:%M:%S.%e] [%P] [%l] %v");
        tula::logging::init(spdlog::level::from_str(log_level), false);
        if (*status) {
            print_status(status_input, status_evidence);
            return 0;
        }
        const auto start = std::chrono::steady_clock::now();
        kw::Report report;
        if (*s) {
            if (!stubs.empty()) solve.stubs = kids::io::resolve_stubs(YAML::Load(stubs), solve.input);
            if (model_params != "header") {
                solve.model_params_file = model_params;
            }
            solve.positional_model_params = order == "input";
            if (!samples.empty()) {
                solve.samples = range(samples);
            }
            report = kw::run(solve);
        } else if (*w) {
            sweep.sweep.indexing.split_resets = !no_reset;
            report = kw::run(sweep);
        } else if (*f) {
            fit.fitting.model = model_kind(fit_model);
            fit.fitting.window = fit_window(window);
            fit.fitting.loss = fit_loss(loss);
            report = kw::run(fit);
        } else {
            report = run_config(config_file);
        }
        auto ms =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start)
                .count();
        std::cout << "samples=" << report.samples << " channels=" << report.channels;
        if (report.blocks) {
            std::cout << " blocks=" << report.blocks << " probes=" << report.probes;
        }
        std::cout << " elapsed_ms=" << ms << '\n';
        return 0;
    } catch (const CLI::ParseError &e) {
        return app.exit(e);
    } catch (const std::exception &e) {
        std::cerr << "kidscpp: " << e.what() << '\n';
        return 1;
    }
}
