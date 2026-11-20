"""Run the same independent fixtures used by the native CTest runner."""
from pathlib import Path
import gc
import subprocess
import sys
import weakref

import numpy as np
import pytest
import yaml
from kidscpp import reduce as kr

FIXTURES = Path(__file__).resolve().parents[2] / "tests/conformance"
sys.path.insert(0, str(FIXTURES))
from block_data import block_data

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
    data = block_data(index, np.asarray(case["i"], dtype=float), np.asarray(case["q"], dtype=float),
                      case["channels"], case["tone_hz"], center, case.get("selected_channels"))
    result = kr.SweepReduce()(data)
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


@pytest.mark.parametrize("storage", [kr.BlockData, kr.BlockView])
def test_array_boundary_requires_explicit_conversion(storage):
    index = kr.index_sweep(np.array([100., 101., 102.]))
    x = np.arange(6.).reshape(3, 2)
    tone = np.zeros((1, 2))
    index = block_data(index, x, x, [0, 1], tone, 100.).index
    for invalid in (x.astype(np.float32), x.astype(np.int64), np.asfortranarray(x), x[:, ::-1]):
        with pytest.raises(TypeError):
            storage(index, invalid, x, [0, 1])
        with pytest.raises(TypeError):
            storage(index, x, x, [0, 1], time=invalid)
    with pytest.raises(TypeError):
        kr.index_sweep(np.array([100], dtype=np.int64))
    with pytest.raises(TypeError):
        kr.inspect_packets(index, np.array([-1, 0, 1], dtype=np.int64))
    # Both storage choices accept read-only arrays without mutating them.
    x.flags.writeable = False
    result = kr.SweepReduce()(storage(index, x, x, [0, 1]))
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


def test_block_data_owns_arrays_and_retains_result_views():
    i = np.array([[1., 10.], [3., 30.]])
    q = -i.copy()
    index = kr.index_sweep(np.array([100., 100.]), kr.IndexOptions(f_lo_center=100.))
    index = block_data(index, i, q, [0, 1], [[7., 11.]], 100.).index
    raw = kr.BlockData(index, i, q, [0, 1])
    assert not np.shares_memory(raw.i, i)
    assert not np.shares_memory(raw.q, q)
    before = raw.i.copy()
    i[:] = -1234.
    np.testing.assert_array_equal(raw.i, before)
    assert not raw.i.flags.writeable
    view = raw.i
    result = kr.SweepReduce()(raw)
    del raw
    gc.collect()
    np.testing.assert_array_equal(view, before)
    np.testing.assert_array_equal(result.i, [[2., 20.]])
    np.testing.assert_array_equal(result.std_i, [[1., 10.]])


def test_block_view_shares_offset_buffers_and_retains_owners():
    i_owner = np.array([[0., 0.], [1., 10.], [3., 30.], [0., 0.]])
    q_owner = -i_owner.copy()
    time = np.array([[1000.], [1001.]])
    i, q = i_owner[1:3], q_owner[1:3]  # contiguous subarrays with nonzero offset
    index = kr.index_sweep(np.array([100., 100.]), kr.IndexOptions(f_lo_center=100.))
    index = block_data(index, i, q, [0, 1], [[7., 11.]], 100.).index
    raw = kr.BlockView(index, i, q, [0, 1], time=time)
    assert np.shares_memory(raw.i, i)
    assert np.shares_memory(raw.q, q)
    assert np.shares_memory(raw.time, time)
    for array in (raw.i, raw.q, raw.time):
        assert not array.flags.writeable
        with pytest.raises(ValueError):
            array.setflags(write=True)
    del array
    # Mutations before a call are visible; mutation during a call is forbidden.
    i[0] = [5., 50.]
    result = kr.SweepReduce()(raw)
    np.testing.assert_array_equal(result.i, [[4., 40.]])
    np.testing.assert_array_equal(result.std_i, [[1., 10.]])
    owners = [weakref.ref(a) for a in (i_owner, q_owner, time)]
    del index, i, q, i_owner, q_owner, time
    gc.collect()
    assert all(owner() is not None for owner in owners)
    np.testing.assert_array_equal(kr.SweepReduce()(raw).i, result.i)
    exported = raw.i
    del raw
    gc.collect()
    np.testing.assert_array_equal(exported, [[5., 50.], [3., 30.]])
    del exported
    gc.collect()
    assert all(owner() is None for owner in owners)
    np.testing.assert_array_equal(result.i, [[4., 40.]])  # output owns its data


def test_block_view_uses_common_validation_and_handles_empty_data():
    empty = np.empty((0, 0))
    raw = kr.BlockView(kr.index_sweep(np.array([], dtype=float)), empty, empty, [])
    assert raw.time is None
    assert kr.SweepReduce()(raw).i.shape == (0, 0)
    assert not raw.i.flags.writeable
    i = np.ones((2, 1))
    index = kr.index_sweep(np.array([100., 100.]))
    index = block_data(index, i, i, [7], [[1.]], 100.).index
    for options in ({"channels": [9]}, {"channels": [7], "time": np.ones((1, 1))},
                    {"channels": [7], "samples": kr.SampleRange(0, 1)}):
        with pytest.raises(kr.ReductionError):
            kr.BlockView(index, i, i, **options)
    partial = kr.BlockView(index, i[:1], i[:1], [7], samples=kr.SampleRange(0, 1))
    with pytest.raises(kr.ReductionError, match="cover each selected probe"):
        kr.SweepReduce()(partial)


@pytest.mark.parametrize("mode", ["seq", "thr"])
def test_timestream_reduce_accepts_borrowed_blocks(mode):
    from kidscpp.workflow import Execution, TimestreamReduce, TimestreamReduceConfig
    case = NUMERIC["solve"]
    i, q = (np.asarray(case[name], dtype=float) for name in ("i", "q"))
    index = kr.index_sweep(np.full(len(i), 100.))
    index = block_data(index, i, q, case["channels"], np.zeros((1, i.shape[1])), 100.).index
    columns = {name: getattr(index.block_table, name) for name in index.block_table.units}
    columns["data_kind"] = np.array([8], dtype=np.int64)
    index = kr.BlockIndex(index.samples, kr.BlockIndexTable(**columns), index.probe_axis, index.chan_axis)
    borrowed = kr.BlockView(index, i, q, case["channels"])
    owned = kr.BlockData(index, i, q, case["channels"])
    model = kr.bind_model_params(model_params_case(), index, 0)
    assert model.block == 0
    solver = kr.TimeStreamSolver(model, case["channels"])
    step = TimestreamReduce(TimestreamReduceConfig(
        case["normalization"], Execution(mode, 1 if mode == "seq" else 2, 1)))
    result, other = step(borrowed, solver), step(owned, solver)
    match(result.x, case["expected"]["x"])
    match(result.r, case["expected"]["r"])
    for name in ("x", "r", "flags"):
        np.testing.assert_array_equal(getattr(result, name), getattr(other, name))
    model = model_params_case()
    other_solver = kr.TimeStreamSolver(kr.ModelParamsTable(
        [8], model.f_in_hz, model.model, model.parameters), [8])
    with pytest.raises(ValueError, match="unbound block"):
        step(borrowed, other_solver)

    with pytest.raises(ValueError, match="channel"):
        kr.bind_model_params(other_solver.model_params, index, 0)
    with pytest.raises(ValueError, match="acquired block"):
        kr.bind_model_params(model, index, 1)
