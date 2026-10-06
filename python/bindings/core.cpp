#include "common.h"
#include <array>
#include <kids/reduction/model.h>
#include <kids/version.h>

NB_MODULE(_core, m) {
    m.doc() = "Production Kidscpp reduction operations (kids.reduction/1).";
    m.attr("contract_version") = nb::str(kr::contract_version.data());
    m.def("build_info", [] {
        nb::dict result;
        result["version"] = std::string(kids::build::version);
        result["git_revision"] = std::string(kids::build::git_revision);
        result["git_state"] = std::string(kids::build::git_state);
        result["compiler"] = std::string(kids::build::compiler);
        result["contract"] = std::string(kr::contract_version);
        result["index_bytes"] = sizeof(kr::Index);
        result["spack_dag_hash"] = std::string(kids::build::dag_hash);
        return result;
    });
    nb::exception<kr::Error> error(m, "ReductionError", PyExc_ValueError);
    nb::register_exception_translator(
        [](const std::exception_ptr &p, void *payload) {
            try {
                std::rethrow_exception(p);
            } catch (const kr::Error &e) {
                constexpr std::array names{"shape",       "selection",     "frequency",
                                           "calibration", "normalization", "input"};
                auto type = nb::borrow<nb::object>(static_cast<PyObject *>(payload));
                auto instance = type(e.what());
                instance.attr("code") = names.at(static_cast<std::size_t>(e.code()));
                PyErr_SetObject(type.ptr(), instance.ptr());
            }
        },
        error.ptr());
    bind_records(m);
    m.def("gainlintrend_schema", &kr::S21WithGainLinTrend::schema);
    m.def("validate_model_schema", &kr::validate_model_schema);
    m.def(
        "index_sweep",
        [](VectorInput<double> lo, kr::IndexOptions options, const std::vector<kr::SampleRange> &blocks) {
            return kr::index_sweep(as_span(lo), options, blocks);
        },
        "lo_hz"_a.noconvert(), "options"_a = kr::IndexOptions{},
        "explicit_blocks"_a = std::vector<kr::SampleRange>{}, nb::call_guard<nb::gil_scoped_release>());
    m.def("validate_index", &kr::validate_index, "index"_a, nb::call_guard<nb::gil_scoped_release>());
    m.def(
        "inspect_acquisition",
        [](const kr::AcquisitionIndex &index, kr::CompletionEvidence evidence,
           const std::vector<kr::SweepExpectation> &expectations) {
            return kr::inspect_acquisition(index, evidence, expectations);
        },
        "index"_a, "evidence"_a = kr::CompletionEvidence{},
        "expectations"_a = std::vector<kr::SweepExpectation>{}, nb::call_guard<nb::gil_scoped_release>());
    m.def(
        "inspect_packets",
        [](const kr::AcquisitionIndex &index, VectorInput<std::uint32_t> counters) {
            return kr::inspect_packets(index, as_span(counters));
        },
        "index"_a, "counters"_a.noconvert(), nb::call_guard<nb::gil_scoped_release>());
    m.def(
        "prepare_sweep",
        [](const kr::AcquisitionIndex &index, const std::vector<kr::Index> &channels,
           const std::vector<kr::Index> &selected_channels, const std::vector<kr::Index> &selected_blocks,
           kr::SweepGrouping grouping) {
            return kr::prepare_sweep(index, channels, selected_channels, selected_blocks, grouping);
        },
        "index"_a, "channels"_a, "selected_channels"_a = std::vector<kr::Index>{},
        "selected_blocks"_a = std::vector<kr::Index>{}, "grouping"_a = kr::SweepGrouping::frequency,
        nb::call_guard<nb::gil_scoped_release>());
    m.def(
        "reduce_sweep",
        [](MatrixInput i, MatrixInput q, const kr::SweepPlan &plan, MatrixInput tones, double center,
           bool uncertainty, std::optional<kr::SampleRange> window) {
            return kr::reduce_sweep(as_matrix(i), as_matrix(q), plan, as_matrix(tones), center, uncertainty,
                                    window);
        },
        "i"_a.noconvert(), "q"_a.noconvert(), "plan"_a, "tone_hz"_a.noconvert(), "lo_center_hz"_a,
        "uncertainty"_a = true, "sample_window"_a = nb::none(), nb::call_guard<nb::gil_scoped_release>());
    m.def(
        "prepare_calibration",
        [](const kr::Calibration &calibration, const std::vector<kr::Index> &channels) {
            return kr::prepare_calibration(calibration, channels);
        },
        "calibration"_a, "channels"_a, nb::call_guard<nb::gil_scoped_release>());
    m.def("iq_normalization", &kr::iq_normalization, "data_accumlen"_a, "calibration_accumlen"_a);
    m.def(
        "solve_timestream",
        [](MatrixInput i, MatrixInput q, const kr::PreparedCalibration &calibration, double normalization) {
            return kr::solve_timestream(as_matrix(i), as_matrix(q), calibration, normalization);
        },
        "i"_a.noconvert(), "q"_a.noconvert(), "calibration"_a, "normalization"_a = 1.,
        nb::call_guard<nb::gil_scoped_release>());
}
