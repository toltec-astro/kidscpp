#include "common.h"
#include <kids/io/toltec.h>
#include <kids/reduce/workflow.h>
#include <memory>
#include <nanobind/stl/filesystem.h>
#include <nanobind/stl/map.h>

namespace ki = kids::io;
namespace kw = kids::reduce;

namespace {
// Keeping I/O under the GIL serializes calls through this binding.
struct Reader {
  std::unique_ptr<ki::ToltecAcquisition> value;
  explicit Reader(const std::filesystem::path &path)
      : value(std::make_unique<ki::ToltecAcquisition>(path)) {}
  ki::ToltecAcquisition &get() const {
    if (!value)
      throw nb::value_error("ToltecAcquisition is closed");
    return *value;
  }
  void close() {
    if (value) value->close();
    value.reset();
  }
};
} // namespace

NB_MODULE(_native, m) {
  nb::module_::import_("kidscpp._core");
  nb::enum_<kr::FitWindow>(m, "FitWindow")
      .value("none", kr::FitWindow::none)
      .value("boxcar", kr::FitWindow::boxcar)
      .value("gaussian", kr::FitWindow::gaussian)
      .value("lorentzian", kr::FitWindow::lorentzian);
  nb::enum_<kr::FitLoss>(m, "FitLoss")
      .value("linear", kr::FitLoss::linear)
      .value("huber", kr::FitLoss::huber)
      .value("cauchy", kr::FitLoss::cauchy);
  nb::enum_<kr::FitFlag>(m, "FitFlag")
      .value("fit_good", kr::FitFlag::fit_good)
      .value("fit_first_pass_better", kr::FitFlag::fit_first_pass_better)
      .value("seed_large_offset", kr::FitFlag::seed_large_offset)
      .value("seed_not_converged", kr::FitFlag::seed_not_converged)
      .value("seed_out_of_range", kr::FitFlag::seed_out_of_range)
      .value("seed_qr_out_of_range", kr::FitFlag::seed_qr_out_of_range)
      .value("fit_large_offset", kr::FitFlag::fit_large_offset)
      .value("fit_not_converged", kr::FitFlag::fit_not_converged)
      .value("fit_out_of_range", kr::FitFlag::fit_out_of_range)
      .value("fit_qr_out_of_range", kr::FitFlag::fit_qr_out_of_range)
      .value("fit_low_gain", kr::FitFlag::fit_low_gain)
      .value("fit_insufficient_data", kr::FitFlag::fit_insufficient_data)
      .value("fit_invalid_data", kr::FitFlag::fit_invalid_data)
      .value("fit_unusable", kr::FitFlag::fit_unusable);
  auto cFitOptions = nb::class_<kr::FitOptions>(m, "FitOptions");
  const kr::FitOptions fit_defaults;
  cFitOptions.def(
      nb::init<std::string, kr::FitWindow, kr::FitLoss, double, double, double,
               double, double, double, int, bool>(),
      "model"_a = fit_defaults.model, "window"_a = fit_defaults.window,
      "loss"_a = fit_defaults.loss, "window_qr"_a = fit_defaults.window_qr,
      "qr_min"_a = fit_defaults.qr_min, "qr_max"_a = fit_defaults.qr_max,
      "loss_scale"_a = fit_defaults.loss_scale,
      "large_offset_widths"_a = fit_defaults.large_offset_widths,
      "min_gain"_a = fit_defaults.min_gain,
      "max_iterations"_a = fit_defaults.max_iterations,
      "use_uncertainty"_a = fit_defaults.use_uncertainty);
  cFitOptions.def_ro("model", &kr::FitOptions::model);
  cFitOptions.def_ro("window", &kr::FitOptions::window);
  cFitOptions.def_ro("loss", &kr::FitOptions::loss);
  cFitOptions.def_ro("window_qr", &kr::FitOptions::window_qr);
  cFitOptions.def_ro("qr_min", &kr::FitOptions::qr_min);
  cFitOptions.def_ro("qr_max", &kr::FitOptions::qr_max);
  cFitOptions.def_ro("loss_scale", &kr::FitOptions::loss_scale);
  cFitOptions.def_ro("large_offset_widths",
                     &kr::FitOptions::large_offset_widths);
  cFitOptions.def_ro("min_gain", &kr::FitOptions::min_gain);
  cFitOptions.def_ro("max_iterations", &kr::FitOptions::max_iterations);
  cFitOptions.def_ro("use_uncertainty", &kr::FitOptions::use_uncertainty);
  auto cFitDiagnostics = nb::class_<kr::FitDiagnostics>(m, "FitDiagnostics");
  cFitDiagnostics.def_ro("samples", &kr::FitDiagnostics::samples);
  cFitDiagnostics.def_ro("rejected_samples",
                         &kr::FitDiagnostics::rejected_samples);
  cFitDiagnostics.def_ro("iterations", &kr::FitDiagnostics::iterations);
  cFitDiagnostics.def_ro("total_iterations",
                         &kr::FitDiagnostics::total_iterations);
  cFitDiagnostics.def_ro("termination", &kr::FitDiagnostics::termination);
  cFitDiagnostics.def_ro("usable", &kr::FitDiagnostics::usable);
  cFitDiagnostics.def_ro("converged", &kr::FitDiagnostics::converged);
  cFitDiagnostics.def_ro("initial_cost", &kr::FitDiagnostics::initial_cost);
  cFitDiagnostics.def_ro("final_cost", &kr::FitDiagnostics::final_cost);
  cFitDiagnostics.def_ro("rms", &kr::FitDiagnostics::rms);
  cFitDiagnostics.def_ro("elapsed_seconds",
                         &kr::FitDiagnostics::elapsed_seconds);
  cFitDiagnostics.def_ro("seed_fr", &kr::FitDiagnostics::seed_fr);
  cFitDiagnostics.def_ro("seed_qr", &kr::FitDiagnostics::seed_qr);
  cFitDiagnostics.def_ro("iq_scale", &kr::FitDiagnostics::iq_scale);
  cFitDiagnostics.def_ro("window_center", &kr::FitDiagnostics::window_center);
  cFitDiagnostics.def_ro("first_pass_cost",
                         &kr::FitDiagnostics::first_pass_cost);
  cFitDiagnostics.def_ro("flags", &kr::FitDiagnostics::flags);
  auto cChannelFit = nb::class_<kr::ChannelFit>(m, "ChannelFit");
  cChannelFit.def_ro("model", &kr::ChannelFit::model);
  cChannelFit.def_ro("parameters", &kr::ChannelFit::parameters);
  cChannelFit.def_ro("f_in", &kr::ChannelFit::f_in);
  cChannelFit.def_ro("f_out", &kr::ChannelFit::f_out);
  cChannelFit.def_ro("diagnostics", &kr::ChannelFit::diagnostics);
  auto cSweepFitResult = nb::class_<kr::SweepFitResult>(m, "SweepFitResult");
  cSweepFitResult.def_ro("block", &kr::SweepFitResult::block);
  cSweepFitResult.def_ro("model_params", &kr::SweepFitResult::model_params);
  cSweepFitResult.def_ro("diagnostics", &kr::SweepFitResult::diagnostics);
  auto cExecution = nb::class_<kw::Execution>(m, "Execution");
  cExecution.def(nb::init<std::string, int, kr::Index>(), "mode"_a = "seq",
                 "threads"_a = 1, "chunk_samples"_a = 4096);
  cExecution.def_ro("mode", &kw::Execution::mode);
  cExecution.def_ro("threads", &kw::Execution::threads);
  cExecution.def_ro("chunk_samples", &kw::Execution::chunk_samples);
  auto cAcquisitionInfo = nb::class_<ki::AcquisitionInfo>(m, "AcquisitionInfo");
  cAcquisitionInfo.def_ro("samples", &ki::AcquisitionInfo::samples);
  cAcquisitionInfo.def_ro("channels", &ki::AcquisitionInfo::channels);
  cAcquisitionInfo.def_ro("obs_type", &ki::AcquisitionInfo::obs_type);
  cAcquisitionInfo.def_ro("lo_center_hz", &ki::AcquisitionInfo::lo_center_hz);
  cAcquisitionInfo.def_ro("accumlen", &ki::AcquisitionInfo::accumlen);
  cAcquisitionInfo.def_ro("sample_frequency_hz",
                          &ki::AcquisitionInfo::sample_frequency_hz);
  cAcquisitionInfo.def_ro("sweep_steps", &ki::AcquisitionInfo::sweep_steps);
  cAcquisitionInfo.def_ro("samples_per_step",
                          &ki::AcquisitionInfo::samples_per_step);
  cAcquisitionInfo.def_ro("source", &ki::AcquisitionInfo::source);
  cAcquisitionInfo.def_ro("time_variable", &ki::AcquisitionInfo::time_variable);
  cAcquisitionInfo.def_ro("time_fields", &ki::AcquisitionInfo::time_fields);
  cAcquisitionInfo.def_ro("acquisition_dimension",
                          &ki::AcquisitionInfo::acquisition_dimension);
  cAcquisitionInfo.def_ro("acquisition_unlimited",
                          &ki::AcquisitionInfo::acquisition_unlimited);
  cAcquisitionInfo.def_ro("tone_header_slots",
                          &ki::AcquisitionInfo::tone_header_slots);
  cAcquisitionInfo.def_ro("metadata", &ki::AcquisitionInfo::metadata);
  cAcquisitionInfo.def_ro("missing_tone_fields",
                          &ki::AcquisitionInfo::missing_tone_fields);
  auto cSampleChunk = nb::class_<ki::SampleChunk>(m, "SampleChunk");
  array_property(cSampleChunk, "i", &ki::SampleChunk::i);
  array_property(cSampleChunk, "q", &ki::SampleChunk::q);
  array_property(cSampleChunk, "time", &ki::SampleChunk::time);
  auto cAcquisitionOptions =
      nb::class_<ki::AcquisitionOptions>(m, "AcquisitionOptions");
  cAcquisitionOptions.def(
      nb::init<kr::IndexOptions, std::vector<kr::SampleRange>,
               std::optional<kr::Index>, kr::CompletionEvidence, bool>(),
      "indexing"_a = kr::IndexOptions{},
      "explicit_blocks"_a = std::vector<kr::SampleRange>{},
      "tone_block"_a = nb::none(), "completion"_a = kr::CompletionEvidence{},
      "include_channel_axis"_a = true);
  cAcquisitionOptions.def_ro("indexing", &ki::AcquisitionOptions::indexing);
  cAcquisitionOptions.def_ro("explicit_blocks",
                             &ki::AcquisitionOptions::explicit_blocks);
  cAcquisitionOptions.def_ro("tone_block", &ki::AcquisitionOptions::tone_block);
  cAcquisitionOptions.def_ro("completion", &ki::AcquisitionOptions::completion);
  cAcquisitionOptions.def_ro("include_channel_axis",
                             &ki::AcquisitionOptions::include_channel_axis);
  // Return metadata by value: Python callers cannot mutate the bound index.
  nb::class_<ki::Block>(m, "Block")
      .def_prop_ro("id", &ki::Block::id)
      .def_prop_ro("samples", &ki::Block::samples)
      .def_prop_ro("data_kind", &ki::Block::data_kind)
      .def_prop_ro("status", [](const ki::Block &b) { return b.status(); })
      .def_prop_ro("index", [](const ki::Block &b) { return b.index(); })
      .def_prop_ro("info", [](const ki::Block &b) { return b.info(); })
      .def("read", [](const ki::Block &b, const std::vector<kr::Index> &channels,
                       std::optional<kr::SampleRange> samples) {
        return b.read(channels, samples);
      }, "channels"_a = std::vector<kr::Index>{}, "samples"_a = nb::none())
      .def("model_params", &ki::Block::model_params, "header_slot"_a = nb::none())
      .def("bind_model_params", &ki::Block::bind_model_params, "table"_a);
  nb::class_<ki::Blocks>(m, "Blocks")
      .def_prop_ro("index", [](const ki::Blocks &b) { return b.index(); })
      .def_prop_ro("status", [](const ki::Blocks &b) { return b.status(); })
      .def_prop_ro("info", [](const ki::Blocks &b) { return b.info(); })
      .def_prop_ro("last", &ki::Blocks::last)
      .def_prop_ro("last_complete", &ki::Blocks::last_complete)
      .def_prop_ro("ongoing", &ki::Blocks::ongoing)
      .def("__len__", &ki::Blocks::size)
      .def("__getitem__", [](const ki::Blocks &b, kr::Index position) {
        if (position < -b.size() || position >= b.size())
          throw nb::index_error("block position is out of range");
        return b.at(position);
      })
      .def("read", [](const ki::Blocks &b, kr::Index block,
                       const std::vector<kr::Index> &channels,
                       std::optional<kr::SampleRange> samples) {
        return b.read(block, channels, samples);
      }, "block"_a = -1, "channels"_a = std::vector<kr::Index>{}, "samples"_a = nb::none())
      .def("read_blocks", [](const ki::Blocks &b, const std::vector<kr::Index> &blocks,
                              const std::vector<kr::Index> &channels,
                              std::optional<kr::SampleRange> samples) {
        return b.read_blocks(blocks, channels, samples);
      }, "blocks"_a = std::vector<kr::Index>{}, "channels"_a = std::vector<kr::Index>{},
         "samples"_a = nb::none());
  nb::class_<Reader>(m, "ToltecAcquisition")
      .def(nb::init<const std::filesystem::path &>(), "path"_a)
      .def("close", &Reader::close)
      .def_prop_ro("is_open", [](const Reader &r) { return r.value && r.value->is_open(); })
      .def(
          "__enter__",
          [](Reader &r) -> Reader & {
            r.get();
            return r;
          },
          nb::rv_policy::reference_internal)
      .def(
          "__exit__",
          [](Reader &r, nb::handle, nb::handle, nb::handle) {
            r.close();
          },
          "exc_type"_a.none(), "exc_value"_a.none(), "traceback"_a.none())
      .def_prop_ro("info", [](const Reader &r) { return r.get().info(); })
      .def("refresh", [](Reader &r) { r.get().refresh(); })
      .def(
          "identify_blocks",
          [](const Reader &r, const ki::AcquisitionOptions &options) {
            return r.get().identify_blocks(options);
          },
          "options"_a = ki::AcquisitionOptions{})
      .def("identify_index", [](const Reader &r, const ki::AcquisitionOptions &options) {
        return r.get().identify_index(options);
      }, "options"_a = ki::AcquisitionOptions{})
      .def(
          "sample_index",
          [](const Reader &r, kr::IndexOptions options,
             const std::vector<kr::SampleRange> &blocks) {
            return r.get().sample_index(options, blocks);
          },
          "options"_a = kr::IndexOptions{},
          "explicit_blocks"_a = std::vector<kr::SampleRange>{})
      .def(
          "index",
          [](const Reader &r, kr::IndexOptions options,
             const std::vector<kr::SampleRange> &blocks,
             std::optional<kr::Index> tone_block) {
            return r.get().index(options, blocks, tone_block);
          },
          "options"_a = kr::IndexOptions{},
          "explicit_blocks"_a = std::vector<kr::SampleRange>{},
          "tone_block"_a = nb::none())
      .def(
          "status",
          [](const Reader &r, const kr::BlockIndex &index,
             kr::CompletionEvidence evidence) {
            return r.get().status(index, evidence);
          },
          "index"_a, "evidence"_a = kr::CompletionEvidence{})
      .def(
          "read",
          [](const Reader &r, kr::SampleRange range,
             const std::vector<kr::Index> &channels) {
            return r.get().read(range, channels);
          },
          "range"_a, "channels"_a = std::vector<kr::Index>{})
      .def("read_block", [](const Reader &r, const kr::BlockIndex &index, kr::Index block,
                           const std::vector<kr::Index> &channels,
                           std::optional<kr::SampleRange> samples) {
        return r.get().read_block(index, block, channels, samples);
      }, "index"_a, "block"_a, "channels"_a = std::vector<kr::Index>{}, "samples"_a = nb::none())
      .def("read_blocks", [](const Reader &r, const kr::BlockIndex &index,
                            const std::vector<kr::Index> &blocks,
                            const std::vector<kr::Index> &channels,
                            std::optional<kr::SampleRange> samples) {
        return r.get().read_blocks(index, blocks, channels, samples);
      }, "index"_a, "blocks"_a = std::vector<kr::Index>{},
         "channels"_a = std::vector<kr::Index>{}, "samples"_a = nb::none())
      .def("lo_hz",
           [](const Reader &r) {
             const auto v = r.get().lo_hz();
             return Eigen::VectorXd(
                 Eigen::Map<const Eigen::VectorXd>(v.data(), v.size()));
           })
      .def("tone_hz", [](const Reader &r) { return r.get().tone_hz(); })
      .def("packet_counts",
           [](const Reader &r) { return r.get().packet_counts(); })
      .def(
          "model_params_table",
          [](const Reader &r, const kr::BlockIndex &index, kr::Index block,
             std::optional<kr::Index> header_slot) {
            return r.get().model_params_table(index, block, header_slot);
          },
          "index"_a, "block"_a, "header_slot"_a = nb::none())
      .def("read_model_params_header", [](const Reader &r, kr::Index slot) {
        return r.get().read_model_params_header(slot);
      }, "slot"_a);
  m.attr("BlockIdentifyConfig") = m.attr("AcquisitionOptions");
  nb::class_<kr::BlockIdentify>(m, "BlockIdentify")
      .def(nb::init<kr::BlockIdentifyConfig>(),
           "config"_a = kr::BlockIdentifyConfig{})
      .def(
          "__call__",
          [](const kr::BlockIdentify &step, const Reader &reader) {
            return step(reader.get());
          },
          "acquisition"_a);
  nb::class_<kr::SweepFitter>(m, "SweepFitter")
      .def(nb::init<kr::FitOptions, kr::Execution>(),
           "options"_a = kr::FitOptions{}, "execution"_a = kr::Execution{})
      .def("__call__", &kr::SweepFitter::operator(), "sweep"_a,
           nb::call_guard<nb::gil_scoped_release>());
  nb::class_<kr::TimestreamReduceConfig>(m, "TimestreamReduceConfig")
      .def(nb::init<double, kr::Execution>(), "normalization"_a = 1.,
           "execution"_a = kr::Execution{});
  nb::class_<kr::TimestreamReduce>(m, "TimestreamReduce")
      .def(nb::init<kr::TimestreamReduceConfig>(),
           "config"_a = kr::TimestreamReduceConfig{})
      .def("__call__", [](const kr::TimestreamReduce &step, const kr::BlockData &data,
                          const kr::TimeStreamSolver &solver) {
        return step(data, solver);
      }, "data"_a, "solver"_a,
           nb::call_guard<nb::gil_scoped_release>())
      .def("__call__", [](const kr::TimestreamReduce &step, const PythonBlockView &data,
                          const kr::TimeStreamSolver &solver) {
        return step(data.view(), solver);
      }, "data"_a, "solver"_a,
           nb::call_guard<nb::gil_scoped_release>());
  nb::class_<kr::DataProdOutputConfig>(m, "DataProdOutputConfig")
      .def(nb::init<std::filesystem::path, std::optional<std::filesystem::path>,
                    std::optional<std::filesystem::path>,
                    std::optional<std::filesystem::path>>(),
           "output"_a, "block_output"_a = nb::none(),
           "chan_output"_a = nb::none(), "probe_output"_a = nb::none());
  nb::class_<ki::TimeStreamWriter>(m, "TimeStreamWriter")
      .def(
          "append",
          [](ki::TimeStreamWriter &out, kr::Index start,
             const kr::TimeStreamSolverResult &data,
             MatrixInput time) { out.append(start, data, as_matrix(time)); },
          "start"_a, "solved"_a, "time"_a.noconvert())
      .def("finish", &ki::TimeStreamWriter::finish);
  nb::class_<kr::DataProdOutput>(m, "DataProdOutput")
      .def(nb::init<kr::DataProdOutputConfig>(), "config"_a)
      .def("__call__",
           nb::overload_cast<const ki::AcquisitionInfo &,
                             const kr::ReducedSweep &>(
               &kr::DataProdOutput::operator(), nb::const_),
           "info"_a, "sweep"_a)
      .def("__call__",
           nb::overload_cast<const ki::AcquisitionInfo &,
                             const kr::SweepFitResult &, const kr::FitOptions &,
                             const kr::BlockIndex &>(
               &kr::DataProdOutput::operator(), nb::const_),
           "info"_a, "fit"_a, "options"_a, "index"_a)
      .def("axes", &kr::DataProdOutput::axes, "info"_a, "index"_a)
      .def(
          "timestream",
          [](const kr::DataProdOutput &step, const ki::AcquisitionInfo &info,
             const kr::TimeStreamSolver &solver, kr::SampleRange samples,
             double norm, const kr::BlockIndex &index) {
            // TimeStreamWriter intentionally has no copy/move of an open
            // handle.
            return new ki::TimeStreamWriter(
                step.timestream(info, solver, samples, norm, index));
          },
          "info"_a, "solver"_a, "samples"_a, "normalization"_a, "index"_a,
          nb::rv_policy::take_ownership);
  m.def(
      "read_model_params_ecsv",
      [](const std::filesystem::path &path,
         const std::vector<kr::Index> &channels) {
        return ki::read_model_params_ecsv(path, channels);
      },
      "path"_a, "positional_channels"_a = std::vector<kr::Index>{});
  m.def(
      "fit_channel",
      [](VectorInput<double> f, VectorInput<double> i, VectorInput<double> q,
         double f_in, const kr::FitOptions &options,
         std::optional<VectorInput<double>> sigma_i,
         std::optional<VectorInput<double>> sigma_q) {
        return kr::fit_channel(
            as_span(f), as_span(i), as_span(q), f_in, options,
            sigma_i ? as_span(*sigma_i) : std::span<const double>{},
            sigma_q ? as_span(*sigma_q) : std::span<const double>{});
      },
      "frequency_hz"_a.noconvert(), "i"_a.noconvert(), "q"_a.noconvert(),
      "f_in_hz"_a, "options"_a = kr::FitOptions{},
      "sigma_i"_a.noconvert() = nb::none(),
      "sigma_q"_a.noconvert() = nb::none(),
      nb::call_guard<nb::gil_scoped_release>());
  m.def("fit", &kw::fit, "sweep"_a, "options"_a = kr::FitOptions{},
        "execution"_a = kw::Execution{},
        nb::call_guard<nb::gil_scoped_release>());
}
