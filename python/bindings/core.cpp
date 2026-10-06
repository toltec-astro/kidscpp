#include "common.h"
#include <array>
#include <kids/model/gainlintrend.h>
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
          constexpr std::array names{"shape",         "selection",
                                     "frequency",     "calibration",
                                     "normalization", "input"};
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
      [](VectorInput<double> lo, kr::IndexOptions options,
         const std::vector<kr::SampleRange> &blocks) {
        return kr::index_sweep(as_span(lo), options, blocks);
      },
      "lo_hz"_a.noconvert(), "options"_a = kr::IndexOptions{},
      "explicit_blocks"_a = std::vector<kr::SampleRange>{},
      nb::call_guard<nb::gil_scoped_release>());
  m.def("validate_index", &kr::validate_index, "index"_a,
        nb::call_guard<nb::gil_scoped_release>());
  m.def(
      "inspect_acquisition",
      [](const kr::BlockIndex &index, kr::CompletionEvidence evidence,
         const std::vector<kr::SweepExpectation> &expectations) {
        return kr::inspect_acquisition(index, evidence, expectations);
      },
      "index"_a, "evidence"_a = kr::CompletionEvidence{},
      "expectations"_a = std::vector<kr::SweepExpectation>{},
      nb::call_guard<nb::gil_scoped_release>());
  m.def(
      "inspect_packets",
      [](const kr::BlockIndex &index, VectorInput<std::uint32_t> counters) {
        return kr::inspect_packets(index, as_span(counters));
      },
      "index"_a, "counters"_a.noconvert(),
      nb::call_guard<nb::gil_scoped_release>());
  nb::class_<kr::SweepReduce>(m, "SweepReduce")
      .def(nb::init<kr::SweepReduceConfig>(),
           "config"_a = kr::SweepReduceConfig{})
      .def(
          "__call__",
          [](const kr::SweepReduce &reduce, MatrixInput i, MatrixInput q,
             kr::BlockIndex index, const std::vector<kr::Index> &channels,
             MatrixInput tones, double center,
             std::optional<kr::SampleRange> window) {
            return reduce(as_matrix(i), as_matrix(q), std::move(index),
                          channels, as_matrix(tones), center, window);
          },
          "i"_a.noconvert(), "q"_a.noconvert(), "index"_a, "input_channels"_a,
          "tone_hz"_a.noconvert(), "lo_center_hz"_a,
          "sample_window"_a = nb::none(),
          nb::call_guard<nb::gil_scoped_release>());
  m.def("iq_normalization", &kr::iq_normalization, "data_accumlen"_a,
        "model_params_accumlen"_a);
  m.def(
      "solve_timestream",
      [](MatrixInput i, MatrixInput q, const kr::TimeStreamSolver &model_params,
         double normalization) {
        return kr::solve_timestream(as_matrix(i), as_matrix(q), model_params,
                                    normalization);
      },
      "i"_a.noconvert(), "q"_a.noconvert(), "model_params"_a,
      "normalization"_a = 1., nb::call_guard<nb::gil_scoped_release>());
}
