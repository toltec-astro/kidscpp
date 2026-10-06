"""Run the same independent fixtures used by the native CTest runner."""
from pathlib import Path
import gc
import subprocess
import sys

import numpy as np
import pytest
import yaml
from kidscpp import reduce as kr

FIXTURES = Path(__file__).resolve().parents[2] / "tests/conformance"
ACQ = yaml.safe_load((FIXTURES / "acquisition-v1.yaml").read_text())
NUMERIC = yaml.safe_load((FIXTURES / "v1.yaml").read_text())


def match(actual, expected):
    expected = np.asarray(expected)
    assert actual.shape == expected.shape
    assert actual.dtype == np.float64
    np.testing.assert_array_equal(np.isnan(actual), np.isnan(expected))
    np.testing.assert_array_equal(np.isposinf(actual), np.isposinf(expected))
    np.testing.assert_array_equal(np.isneginf(actual), np.isneginf(expected))
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-12)


def index_case(case):
    index = kr.index_sweep(
        np.asarray(case["lo_hz"], dtype=np.float64),
        kr.IndexOptions(case.get("split_resets", True), case.get("sample_origin", 0), case.get("lo_center_hz", 100)),
        [kr.SampleRange(*span) for span in case.get("explicit_blocks", [])],
    )
    if "data_kind" in case:
        columns = {name: getattr(index.block_table, name) for name in index.block_table.units}
        columns["data_kind"] = np.asarray(case["data_kind"], dtype=np.int64)
        index = kr.BlockIndex(index.samples, kr.BlockIndexTable(**columns), index.probe_axis)
    return index


def expectations(case):
    return [kr.SweepExpectation(*row) for row in case.get("expectations", [])]


def check_sweep(case, index, center):
    reduce = kr.SweepReduce(kr.SweepReduceConfig(channels=case.get("selected_channels", [])))
    result = reduce(np.asarray(case["i"], dtype=float), np.asarray(case["q"], dtype=float),
                             index, case["channels"], np.asarray(case["tone_hz"], dtype=float), center)
    expected = case["expected"]
    for name in ("i", "q", "frequency_hz"):
        match(getattr(result, name), expected[name])
    match(result.std_i**2, expected["variance_i"])
    assert result.acquired == expected["acquired"]
    assert [b.probes for b in result.bins] == expected["bin_probes"]
    return result


@pytest.mark.parametrize("case", ACQ["cases"], ids=lambda c: c["id"])
def test_acquisition_fixture(case):
    assert ACQ["contract"] == kr.contract_version
    index = index_case(case)
    expected = case["expected"]
    assert [index.samples.begin, index.samples.end] == expected["samples"]
    for table, key in ((index.block_table, "blocks"), (index.probe_axis, "probes")):
        rows = list(zip(*(getattr(table, col).tolist() for col in ACQ["columns"][key])))
        assert rows == [tuple(row) for row in expected[key]]
    assert index.probe_axis.units["f_lo"] == "Hz"
    assert index.chan_axis.dimension == "chan_entry"
    for column in (index.block_table.block, index.probe_axis.sample_start):
        assert column.dtype == np.int64
        assert not column.flags.writeable
    baseline = kr.inspect_acquisition(index, expectations=expectations(case))
    rows = []
    for b in baseline.blocks:
        if b.sweep_coverage is not None:
            c = b.sweep_coverage
            rows.append([b.block, c.expected_samples, c.expected_probes, c.observed_probes,
                         c.short_probes, c.absent_probes, c.received_fraction,
                         c.likely_complete, b.expected_samples_present])
    assert rows == expected["coverage"]
    if "packet_counts" in case:
        packets = kr.inspect_packets(index, np.asarray(case["packet_counts"], dtype=np.uint32))
        p = expected["packet_check"]
        for name in ("missing_packet_ids", "duplicates", "backwards"):
            assert getattr(packets, name) == p[name]
        assert [[g.sample, g.probe, g.previous, g.current, g.missing_packet_ids, g.kind.name]
                for g in packets.gaps] == p["gaps"]
    for policy in case["policies"]:
        evidence = kr.CompletionEvidence(**policy["input"])
        if "error" in policy:
            with pytest.raises(kr.ReductionError) as exc:
                kr.inspect_acquisition(index, evidence, expectations(case))
            assert exc.value.code == policy["error"]
            continue
        status = kr.inspect_acquisition(index, evidence, expectations(case))
        assert [b.completion.name for b in status.blocks] == policy["expected"]["sources"]
        for name, value in policy["expected"].items():
            if name != "sources":
                assert getattr(status, name) == value
    if "reduction" in case:
        check_sweep(case["reduction"], index, 100.)


@pytest.mark.parametrize("case", ACQ["errors"], ids=lambda c: c["id"])
def test_error_categories(case):
    with pytest.raises(kr.ReductionError) as exc:
        index = index_case(case)
        if case["stage"] == "packets":
            kr.inspect_packets(index, np.asarray(case["packet_counts"], dtype=np.uint32))
        elif case["stage"] == "status":
            kr.inspect_acquisition(index, expectations=expectations(case))
    assert exc.value.code == case["error"]


def test_sweep_fixture_and_owned_views():
    case = NUMERIC["sweep"]
    result = check_sweep(case, index_case(case), case["lo_center_hz"])
    array = result.i
    assert np.shares_memory(array, result.i)
    del result
    gc.collect()
    match(array, case["expected"]["i"])
    with pytest.raises(ValueError):
        array[0, 0] = 42


def model_params_case():
    case = NUMERIC["solve"]
    return kr.ModelParamsTable(case["channels"], np.asarray(case["f_in_hz"], dtype=float),
                          kr.gainlintrend_schema(), np.asarray(case["parameters"], dtype=float))


def test_solve_fixture_schema_reordering_and_chunks():
    case = NUMERIC["solve"]
    model_params = model_params_case()
    prepared = kr.TimeStreamSolver(model_params, case["channels"])
    i, q = (np.asarray(case[name], dtype=float) for name in ("i", "q"))
    result = kr.solve_timestream(i, q, prepared, case["normalization"])
    match(result.x, case["expected"]["x"])
    match(result.r, case["expected"]["r"])
    assert result.flags.dtype == np.uint8
    np.testing.assert_array_equal(result.flags, case["expected"]["flags"])
    pieces = [kr.solve_timestream(i[a:b], q[a:b], prepared) for a, b in ((0, 1), (1, 4))]
    match(np.concatenate([p.x for p in pieces]), result.x)
    schema = kr.ModelSchema(model_params.model.name, model_params.model.version,
                            list(reversed(model_params.model.parameters)))
    reordered = kr.ModelParamsTable(model_params.channels, model_params.f_in_hz, schema,
                              model_params.parameters[:, ::-1].copy())
    other = kr.solve_timestream(i, q, kr.TimeStreamSolver(reordered, case["channels"]))
    match(other.x, result.x)
    assert kr.iq_normalization(2097152, 524288) == 4
    with pytest.raises(kr.ReductionError) as exc:
        kr.TimeStreamSolver(model_params, [999])
    assert exc.value.code == "selection"


def test_model_params_copies_inputs_and_preserves_unknown_schema():
    parameters = np.ones((1, 3))
    schema = kr.ModelSchema("FutureModel", 8, [kr.ParameterColumn(n, "Hz") for n in ("a", "b", "c")])
    cal = kr.ModelParamsTable([9], np.array([100.]), schema, parameters)
    parameters[:] = 20
    np.testing.assert_array_equal(cal.parameters, np.ones((1, 3)))
    kr.validate_model_schema(cal.model)
    with pytest.raises(kr.ReductionError) as exc:
        kr.TimeStreamSolver(cal, [9])
    assert exc.value.code == "calibration"


def test_axis_identity_columns_reject_lossy_conversion():
    index = kr.index_sweep(np.array([100., 101.]))
    columns = {name: getattr(index.block_table, name).copy() for name in index.block_table.units}
    table = kr.BlockIndexTable(**columns)
    columns["block"][:] = 50
    np.testing.assert_array_equal(table.block, [0])
    columns["block"] = np.array([0.9])
    with pytest.raises(TypeError):
        kr.BlockIndexTable(**columns)
    with pytest.raises(ValueError):
        table.block.setflags(write=True)


def test_array_boundary_requires_explicit_conversion():
    index = kr.index_sweep(np.array([100., 101., 102.]))
    x = np.arange(6.).reshape(3, 2)
    tone = np.zeros((1, 2))
    for invalid in (x.astype(np.float32), x.astype(np.int64), np.asfortranarray(x), x[:, ::-1]):
        with pytest.raises(TypeError):
            kr.SweepReduce()(invalid, x, index, [0, 1], tone, 100.)
    with pytest.raises(TypeError):
        kr.index_sweep(np.array([100], dtype=np.int64))
    with pytest.raises(TypeError):
        kr.inspect_packets(index, np.array([-1, 0, 1], dtype=np.int64))
    # Borrowing read-only input is supported and no input is mutated.
    x.flags.writeable = False
    result = kr.SweepReduce()(x, x, index, [0, 1], tone, 100.)
    np.testing.assert_array_equal(result.i, x)


def test_core_import_does_not_load_workflow_or_tolteca():
    subprocess.run([sys.executable, "-c", "import kidscpp, sys; "
                    "assert 'kidscpp._native' not in sys.modules; "
                    "assert not any(n.startswith('tolteca') for n in sys.modules)"], check=True)


def test_native_fit_uses_existing_reference_cases():
    from kidscpp.fitting import fit_channel
    with (FIXTURES / "fitting-v1.txt").open() as stream:
        count = int(stream.readline())
        for _ in range(count):
            n, tone, output, flag = stream.readline().split()
            parameters = np.fromstring(stream.readline(), sep=" ")
            values = np.array([np.fromstring(stream.readline(), sep=" ") for _ in range(int(n))])
            fit = fit_channel(*(np.ascontiguousarray(values[:, j]) for j in range(3)), float(tone))
            assert fit.diagnostics.flags == int(flag)
            assert fit.f_out == pytest.approx(float(output), abs=.001, rel=0)
            np.testing.assert_allclose(fit.parameters, parameters, rtol=2e-6, atol=1e-7)
