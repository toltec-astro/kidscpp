#include "common.h"

void bind_records(nb::module_ &m) {
  auto cSampleRange = nb::class_<kr::SampleRange>(m, "SampleRange");
  cSampleRange.def(nb::init<kr::Index, kr::Index>(), "begin"_a, "end"_a);
  cSampleRange.def_ro("begin", &kr::SampleRange::begin);
  cSampleRange.def_ro("end", &kr::SampleRange::end);
  auto cIndexOptions = nb::class_<kr::IndexOptions>(m, "IndexOptions");
  cIndexOptions.def(nb::init<bool, kr::Index, double>(),
                    "split_resets"_a = true, "sample_origin"_a = 0,
                    "f_lo_center"_a = 0.);
  cIndexOptions.def_ro("split_resets", &kr::IndexOptions::split_resets);
  cIndexOptions.def_ro("sample_origin", &kr::IndexOptions::sample_origin);
  cIndexOptions.def_ro("f_lo_center", &kr::IndexOptions::f_lo_center);
  auto cCompletionEvidence =
      nb::class_<kr::CompletionEvidence>(m, "CompletionEvidence");
  cCompletionEvidence.def(
      nb::init<std::optional<kr::Index>, bool, bool, double>(),
      "completed_through"_a = nb::none(), "last_block_complete"_a = false,
      "accept_sweep_heuristic"_a = false, "sweep_completion_fraction"_a = 0.9);
  cCompletionEvidence.def_ro("completed_through",
                             &kr::CompletionEvidence::completed_through);
  cCompletionEvidence.def_ro("last_block_complete",
                             &kr::CompletionEvidence::last_block_complete);
  cCompletionEvidence.def_ro("accept_sweep_heuristic",
                             &kr::CompletionEvidence::accept_sweep_heuristic);
  cCompletionEvidence.def_ro(
      "sweep_completion_fraction",
      &kr::CompletionEvidence::sweep_completion_fraction);
  auto cSweepExpectation =
      nb::class_<kr::SweepExpectation>(m, "SweepExpectation");
  cSweepExpectation.def(nb::init<kr::Index, kr::Index, kr::Index>(),
                        "block"_a.noconvert(), "probes"_a,
                        "samples_per_probe"_a);
  cSweepExpectation.def_ro("block", &kr::SweepExpectation::block);
  cSweepExpectation.def_ro("probes", &kr::SweepExpectation::probes);
  cSweepExpectation.def_ro("samples_per_probe",
                           &kr::SweepExpectation::samples_per_probe);
  auto cBlockIndexTable = nb::class_<kr::BlockIndexTable>(m, "BlockIndexTable");
  cBlockIndexTable.def(nb::init<>());
  array_property(cBlockIndexTable, "block", &kr::BlockIndexTable::block);
  array_property(cBlockIndexTable, "data_kind",
                 &kr::BlockIndexTable::data_kind);
  array_property(cBlockIndexTable, "sample_start",
                 &kr::BlockIndexTable::sample_start);
  array_property(cBlockIndexTable, "sample_end",
                 &kr::BlockIndexTable::sample_end);
  array_property(cBlockIndexTable, "chan_start",
                 &kr::BlockIndexTable::chan_start);
  array_property(cBlockIndexTable, "chan_end", &kr::BlockIndexTable::chan_end);
  array_property(cBlockIndexTable, "probe_start",
                 &kr::BlockIndexTable::probe_start);
  array_property(cBlockIndexTable, "probe_end",
                 &kr::BlockIndexTable::probe_end);
  cBlockIndexTable.def(
      nb::new_([](kr::IndexColumn block, kr::IndexColumn data_kind,
                  kr::IndexColumn sample_start, kr::IndexColumn sample_end,
                  kr::IndexColumn chan_start, kr::IndexColumn chan_end,
                  kr::IndexColumn probe_start, kr::IndexColumn probe_end) {
        kr::BlockIndexTable result;
        result.block = std::move(block);
        result.data_kind = std::move(data_kind);
        result.sample_start = std::move(sample_start);
        result.sample_end = std::move(sample_end);
        result.chan_start = std::move(chan_start);
        result.chan_end = std::move(chan_end);
        result.probe_start = std::move(probe_start);
        result.probe_end = std::move(probe_end);
        kr::validate_columns(result);
        return result;
      }),
      "block"_a.noconvert(), "data_kind"_a.noconvert(),
      "sample_start"_a.noconvert(), "sample_end"_a.noconvert(),
      "chan_start"_a.noconvert(), "chan_end"_a.noconvert(),
      "probe_start"_a.noconvert(), "probe_end"_a.noconvert());
  table_methods(cBlockIndexTable);
  auto cProbeAxisTable = nb::class_<kr::ProbeAxisTable>(m, "ProbeAxisTable");
  cProbeAxisTable.def(nb::init<>());
  array_property(cProbeAxisTable, "block", &kr::ProbeAxisTable::block);
  array_property(cProbeAxisTable, "step", &kr::ProbeAxisTable::step);
  array_property(cProbeAxisTable, "n_samples", &kr::ProbeAxisTable::n_samples);
  array_property(cProbeAxisTable, "sample_start",
                 &kr::ProbeAxisTable::sample_start);
  array_property(cProbeAxisTable, "sample_end",
                 &kr::ProbeAxisTable::sample_end);
  array_property(cProbeAxisTable, "f_lo", &kr::ProbeAxisTable::f_lo);
  array_property(cProbeAxisTable, "f_sweep", &kr::ProbeAxisTable::f_sweep);
  cProbeAxisTable.def(
      nb::new_([](kr::IndexColumn block, kr::IndexColumn step,
                  kr::IndexColumn n_samples, kr::IndexColumn sample_start,
                  kr::IndexColumn sample_end, Eigen::ArrayXd f_lo,
                  Eigen::ArrayXd f_sweep) {
        kr::ProbeAxisTable result;
        result.block = std::move(block);
        result.step = std::move(step);
        result.n_samples = std::move(n_samples);
        result.sample_start = std::move(sample_start);
        result.sample_end = std::move(sample_end);
        result.f_lo = std::move(f_lo);
        result.f_sweep = std::move(f_sweep);
        kr::validate_columns(result);
        return result;
      }),
      "block"_a.noconvert(), "step"_a.noconvert(), "n_samples"_a.noconvert(),
      "sample_start"_a.noconvert(), "sample_end"_a.noconvert(), "f_lo"_a,
      "f_sweep"_a);
  table_methods(cProbeAxisTable);
  auto cChanAxisTable = nb::class_<kr::ChanAxisTable>(m, "ChanAxisTable");
  cChanAxisTable.def(nb::init<>());
  array_property(cChanAxisTable, "block", &kr::ChanAxisTable::block);
  array_property(cChanAxisTable, "chan", &kr::ChanAxisTable::chan);
  array_property(cChanAxisTable, "f_tone", &kr::ChanAxisTable::f_tone);
  array_property(cChanAxisTable, "f_chan", &kr::ChanAxisTable::f_chan);
  array_property(cChanAxisTable, "tone_amp", &kr::ChanAxisTable::tone_amp);
  array_property(cChanAxisTable, "tone_phase", &kr::ChanAxisTable::tone_phase);
  array_property(cChanAxisTable, "tone_mask", &kr::ChanAxisTable::tone_mask);
  cChanAxisTable.def(
      nb::new_([](kr::IndexColumn block, kr::IndexColumn chan,
                  Eigen::ArrayXd f_tone, Eigen::ArrayXd f_chan,
                  Eigen::ArrayXd tone_amp, Eigen::ArrayXd tone_phase,
                  kr::BoolColumn tone_mask) {
        kr::ChanAxisTable result;
        result.block = std::move(block);
        result.chan = std::move(chan);
        result.f_tone = std::move(f_tone);
        result.f_chan = std::move(f_chan);
        result.tone_amp = std::move(tone_amp);
        result.tone_phase = std::move(tone_phase);
        result.tone_mask = std::move(tone_mask);
        kr::validate_columns(result);
        return result;
      }),
      "block"_a.noconvert(), "chan"_a.noconvert(), "f_tone"_a, "f_chan"_a,
      "tone_amp"_a, "tone_phase"_a, "tone_mask"_a.noconvert());
  table_methods(cChanAxisTable);
  auto cBlockIndex = nb::class_<kr::BlockIndex>(m, "BlockIndex");
  cBlockIndex.def(nb::init<kr::SampleRange, kr::BlockIndexTable,
                           kr::ProbeAxisTable, kr::ChanAxisTable>(),
                  "samples"_a, "block_table"_a, "probe_axis"_a,
                  "chan_axis"_a = kr::ChanAxisTable{});
  cBlockIndex.def_ro("samples", &kr::BlockIndex::samples);
  cBlockIndex.def_ro("block_table", &kr::BlockIndex::block_table);
  cBlockIndex.def_ro("probe_axis", &kr::BlockIndex::probe_axis);
  cBlockIndex.def_ro("chan_axis", &kr::BlockIndex::chan_axis);
  cBlockIndex.def_ro("status", &kr::BlockIndex::status);
  nb::enum_<kr::CompletionSource>(m, "CompletionSource")
      .value("unconfirmed", kr::CompletionSource::unconfirmed)
      .value("next_block", kr::CompletionSource::next_block)
      .value("caller", kr::CompletionSource::caller)
      .value("sample_coverage_heuristic",
             kr::CompletionSource::sample_coverage_heuristic);
  nb::enum_<kr::PacketGapKind>(m, "PacketGapKind")
      .value("missing", kr::PacketGapKind::missing)
      .value("duplicate", kr::PacketGapKind::duplicate)
      .value("backward", kr::PacketGapKind::backward);
  auto cSweepCoverage = nb::class_<kr::SweepCoverage>(m, "SweepCoverage");
  cSweepCoverage.def_ro("expected_samples",
                        &kr::SweepCoverage::expected_samples);
  cSweepCoverage.def_ro("expected_probes", &kr::SweepCoverage::expected_probes);
  cSweepCoverage.def_ro("observed_probes", &kr::SweepCoverage::observed_probes);
  cSweepCoverage.def_ro("short_probes", &kr::SweepCoverage::short_probes);
  cSweepCoverage.def_ro("absent_probes", &kr::SweepCoverage::absent_probes);
  cSweepCoverage.def_ro("received_fraction",
                        &kr::SweepCoverage::received_fraction);
  cSweepCoverage.def_ro("completion_threshold",
                        &kr::SweepCoverage::completion_threshold);
  cSweepCoverage.def_ro("likely_complete", &kr::SweepCoverage::likely_complete);
  auto cPacketGap = nb::class_<kr::PacketGap>(m, "PacketGap");
  cPacketGap.def_ro("sample", &kr::PacketGap::sample);
  cPacketGap.def_ro("probe", &kr::PacketGap::probe);
  cPacketGap.def_ro("previous", &kr::PacketGap::previous);
  cPacketGap.def_ro("current", &kr::PacketGap::current);
  cPacketGap.def_ro("missing_packet_ids", &kr::PacketGap::missing_packet_ids);
  cPacketGap.def_ro("kind", &kr::PacketGap::kind);
  auto cPacketCheck = nb::class_<kr::PacketCheck>(m, "PacketCheck");
  cPacketCheck.def_ro("missing_packet_ids",
                      &kr::PacketCheck::missing_packet_ids);
  cPacketCheck.def_ro("duplicates", &kr::PacketCheck::duplicates);
  cPacketCheck.def_ro("backwards", &kr::PacketCheck::backwards);
  cPacketCheck.def_ro("gaps", &kr::PacketCheck::gaps);
  auto cBlockStatus = nb::class_<kr::BlockStatus>(m, "BlockStatus");
  cBlockStatus.def_ro("block", &kr::BlockStatus::block);
  cBlockStatus.def_ro("data_kind", &kr::BlockStatus::data_kind);
  cBlockStatus.def_ro("samples", &kr::BlockStatus::samples);
  cBlockStatus.def_ro("completion", &kr::BlockStatus::completion);
  cBlockStatus.def_ro("expected_samples_present",
                      &kr::BlockStatus::expected_samples_present);
  cBlockStatus.def_ro("sweep_coverage", &kr::BlockStatus::sweep_coverage);
  cBlockStatus.def_prop_ro("complete", &kr::BlockStatus::complete);
  auto cAcquisitionStatus =
      nb::class_<kr::AcquisitionStatus>(m, "AcquisitionStatus");
  cAcquisitionStatus.def_ro("samples", &kr::AcquisitionStatus::samples);
  cAcquisitionStatus.def_ro("blocks", &kr::AcquisitionStatus::blocks);
  cAcquisitionStatus.def_ro("last_complete_block",
                            &kr::AcquisitionStatus::last_complete_block);
  cAcquisitionStatus.def_ro("ongoing_block",
                            &kr::AcquisitionStatus::ongoing_block);
  cAcquisitionStatus.def_ro("last_complete_probe",
                            &kr::AcquisitionStatus::last_complete_probe);
  cAcquisitionStatus.def_ro("ongoing_probe",
                            &kr::AcquisitionStatus::ongoing_probe);
  cAcquisitionStatus.def_ro("completed_sample_end",
                            &kr::AcquisitionStatus::completed_sample_end);
  cAcquisitionStatus.def_ro("packet_check",
                            &kr::AcquisitionStatus::packet_check);
  auto cSweepBin = nb::class_<kr::SweepBin>(m, "SweepBin");
  cSweepBin.def_ro("block", &kr::SweepBin::block);
  cSweepBin.def_ro("lo_hz", &kr::SweepBin::lo_hz);
  cSweepBin.def_ro("spans", &kr::SweepBin::spans);
  cSweepBin.def_ro("probes", &kr::SweepBin::probes);
  auto cBlockData = nb::class_<kr::BlockData>(m, "BlockData");
  cBlockData.def(nb::new_([](kr::BlockIndex index, MatrixInput i, MatrixInput q,
                            std::vector<kr::Index> channels,
                            const std::vector<kr::Index> &blocks,
                            std::optional<kr::SampleRange> samples,
                            std::optional<MatrixInput> time) {
    const auto selected = kr::select_blocks(index, blocks);
    const auto range = samples.value_or(kr::block_sample_range(index, selected));
    kr::BlockData data{std::move(index), selected, std::move(channels), range,
                       kr::Matrix(as_matrix(i)), kr::Matrix(as_matrix(q)),
                       time ? kr::Matrix(as_matrix(*time)) : kr::Matrix{}};
    kr::validate_block_data(data);
    return data;
  }), "index"_a, "i"_a.noconvert(), "q"_a.noconvert(), "channels"_a,
      "blocks"_a = std::vector<kr::Index>{}, "samples"_a = nb::none(),
      "time"_a.noconvert() = nb::none());
  cBlockData.def_ro("index", &kr::BlockData::index);
  cBlockData.def_ro("blocks", &kr::BlockData::blocks);
  cBlockData.def_ro("channels", &kr::BlockData::channels);
  cBlockData.def_ro("samples", &kr::BlockData::samples);
  array_property(cBlockData, "i", &kr::BlockData::i);
  array_property(cBlockData, "q", &kr::BlockData::q);
  array_property(cBlockData, "time", &kr::BlockData::time);
  auto cBlockView = nb::class_<PythonBlockView>(m, "BlockView",
      "Identified block data borrowing float64 C-contiguous buffers. Keeps their "
      "owners alive; do not resize buffers while the view exists or mutate them "
      "during reduction.");
  cBlockView.def(nb::new_([](kr::BlockIndex index, MatrixInput i, MatrixInput q,
                            std::vector<kr::Index> channels,
                            const std::vector<kr::Index> &blocks,
                            std::optional<kr::SampleRange> samples,
                            std::optional<MatrixInput> time) {
    auto selected = kr::select_blocks(index, blocks);
    const auto range = samples.value_or(kr::block_sample_range(index, selected));
    PythonBlockView data{std::move(index), std::move(selected), std::move(channels),
                         range, std::move(i), std::move(q), std::move(time)};
    kr::validate_block_data(data.view());
    return data;
  }), "index"_a, "i"_a.noconvert(), "q"_a.noconvert(), "channels"_a,
      "blocks"_a = std::vector<kr::Index>{}, "samples"_a = nb::none(),
      "time"_a.noconvert() = nb::none());
  cBlockView.def_ro("index", &PythonBlockView::index);
  cBlockView.def_ro("blocks", &PythonBlockView::blocks);
  cBlockView.def_ro("channels", &PythonBlockView::channels);
  cBlockView.def_ro("samples", &PythonBlockView::samples);
  // Export fresh read-only views, retaining this wrapper and hence the original
  // owners. Returning an incoming ndarray directly could expose its write flag.
  auto buffer = [](nb::handle self, const MatrixInput &array) {
    static const double empty{};
    return MatrixInput(array.size() ? array.data() : &empty,
                       {array.shape(0), array.shape(1)}, self);
  };
  cBlockView.def_prop_ro("i", [buffer](nb::handle self) {
    return buffer(self, nb::cast<const PythonBlockView &>(self).i);
  });
  cBlockView.def_prop_ro("q", [buffer](nb::handle self) {
    return buffer(self, nb::cast<const PythonBlockView &>(self).q);
  });
  cBlockView.def_prop_ro("time", [buffer](nb::handle self) -> nb::object {
    const auto &time = nb::cast<const PythonBlockView &>(self).time;
    return time ? nb::cast(buffer(self, *time)) : nb::none();
  });
  auto cReducedSweep = nb::class_<kr::ReducedSweep>(m, "ReducedSweep");
  cReducedSweep.def_ro("index", &kr::ReducedSweep::index);
  cReducedSweep.def_ro("channels", &kr::ReducedSweep::channels);
  cReducedSweep.def_ro("input_channels", &kr::ReducedSweep::input_channels);
  cReducedSweep.def_ro("columns", &kr::ReducedSweep::columns);
  cReducedSweep.def_ro("bins", &kr::ReducedSweep::bins);
  cReducedSweep.def_ro("acquired", &kr::ReducedSweep::acquired);
  array_property(cReducedSweep, "i", &kr::ReducedSweep::i);
  array_property(cReducedSweep, "q", &kr::ReducedSweep::q);
  array_property(cReducedSweep, "std_i", &kr::ReducedSweep::std_i);
  array_property(cReducedSweep, "std_q", &kr::ReducedSweep::std_q);
  array_property(cReducedSweep, "frequency_hz",
                 &kr::ReducedSweep::frequency_hz);
  array_property(cReducedSweep, "finite_i", &kr::ReducedSweep::finite_i);
  array_property(cReducedSweep, "finite_q", &kr::ReducedSweep::finite_q);
  auto cParameterColumn = nb::class_<kr::ParameterColumn>(m, "ParameterColumn");
  cParameterColumn.def(nb::init<std::string, std::string>(), "name"_a,
                       "unit"_a = "");
  cParameterColumn.def_ro("name", &kr::ParameterColumn::name);
  cParameterColumn.def_ro("unit", &kr::ParameterColumn::unit);
  auto cModelSchema = nb::class_<kr::ModelSchema>(m, "ModelSchema");
  cModelSchema.def(
      nb::init<std::string, std::uint32_t, std::vector<kr::ParameterColumn>>(),
      "name"_a, "version"_a, "parameters"_a);
  cModelSchema.def_ro("name", &kr::ModelSchema::name);
  cModelSchema.def_ro("version", &kr::ModelSchema::version);
  cModelSchema.def_ro("parameters", &kr::ModelSchema::parameters);
  auto cModelParamsTable =
      nb::class_<kr::ModelParamsTable>(m, "ModelParamsTable");
  cModelParamsTable.def(
      nb::init<std::vector<kr::Index>, Eigen::VectorXd, kr::ModelSchema,
               kr::Matrix, std::optional<double>, std::string, Eigen::VectorXd,
               std::vector<std::uint32_t>>(),
      "channels"_a, "f_in_hz"_a, "model"_a, "parameters"_a,
      "accumlen"_a = nb::none(), "source"_a = "",
      "f_out_hz"_a = Eigen::VectorXd{},
      "fit_flags"_a = std::vector<std::uint32_t>{});
  cModelParamsTable.def_ro("channels", &kr::ModelParamsTable::channels);
  cModelParamsTable.def_ro("model", &kr::ModelParamsTable::model);
  cModelParamsTable.def_ro("accumlen", &kr::ModelParamsTable::accumlen);
  cModelParamsTable.def_ro("source", &kr::ModelParamsTable::source);
  cModelParamsTable.def_ro("block", &kr::ModelParamsTable::block);
  cModelParamsTable.def_ro("fit_flags", &kr::ModelParamsTable::fit_flags);
  array_property(cModelParamsTable, "f_in_hz", &kr::ModelParamsTable::f_in_hz);
  array_property(cModelParamsTable, "parameters",
                 &kr::ModelParamsTable::parameters);
  array_property(cModelParamsTable, "f_out_hz",
                 &kr::ModelParamsTable::f_out_hz);
  nb::class_<kr::TimeStreamSolver>(m, "TimeStreamSolver")
      .def(nb::new_([](const kr::ModelParamsTable &table,
                       const std::vector<kr::Index> &channels) {
             return kr::TimeStreamSolver(table, channels);
           }),
           "model_params"_a, "channels"_a)
      .def(
          "__call__",
          [](const kr::TimeStreamSolver &solver, MatrixInput i, MatrixInput q,
             double norm) {
            return solver({as_matrix(i), as_matrix(q)}, norm);
          },
          "i"_a.noconvert(), "q"_a.noconvert(), "normalization"_a = 1.,
          nb::call_guard<nb::gil_scoped_release>())
      .def_prop_ro(
          "model_params",
          [](const kr::TimeStreamSolver &p) { return p.model_params(); })
      .def_prop_ro("coefficients",
                   [](const kr::TimeStreamSolver &p) {
                     return kr::Matrix(p.coefficients());
                   })
      .def_prop_ro(
          "flags",
          [](const kr::TimeStreamSolver &p) { return p.flags().eval(); })
      .def_prop_ro("channels", &kr::TimeStreamSolver::channels);
  auto cTimeStreamSolverResult =
      nb::class_<kr::TimeStreamSolverResult>(m, "TimeStreamSolverResult");
  array_property(cTimeStreamSolverResult, "x", &kr::TimeStreamSolverResult::x);
  array_property(cTimeStreamSolverResult, "r", &kr::TimeStreamSolverResult::r);
  array_property(cTimeStreamSolverResult, "flags",
                 &kr::TimeStreamSolverResult::flags);
  nb::enum_<kr::SampleFlag>(m, "SampleFlag")
      .value("valid", kr::SampleFlag::valid)
      .value("nonfinite_input", kr::SampleFlag::nonfinite_input)
      .value("singular_response", kr::SampleFlag::singular_response)
      .value("nonfinite_output", kr::SampleFlag::nonfinite_output)
      .value("invalid_model", kr::SampleFlag::invalid_model)
      .value("recovery_failed", kr::SampleFlag::recovery_failed)
      .value("condition_high", kr::SampleFlag::condition_high)
      .value("outside_domain", kr::SampleFlag::outside_domain)
      .value("unstable_response", kr::SampleFlag::unstable_response);
  nb::enum_<kr::ModelFlag>(m, "ModelFlag")
      .value("model_good", kr::ModelFlag::model_good)
      .value("nonphysical_model", kr::ModelFlag::nonphysical_model)
      .value("unusable_model", kr::ModelFlag::unusable_model);
}
