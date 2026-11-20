"""Independent Python/C++ comparisons; no substitute Python algorithms here.

The tests deliberately import the installed Tolteca implementation. Full rolling
status, fitting and calibrated I/Q inversion are not yet
available as matching Python contract operations; native fixtures cover those.
"""
from pathlib import Path
import gc
import subprocess
import sys

import numpy as np
import pytest
import xarray as xr
import yaml
from astropy import units as u
from astropy.table import Table
from netCDF4 import Dataset
from kidscpp import reduce as kr
from kidscpp.io import ToltecAcquisition, read_model_params_ecsv
from kidscpp.fitting import fit, Execution, FitOptions
from kidscpp.workflow import (BlockIdentify as NativeBlockIdentify, SweepFitter,
    TimestreamReduce, TimestreamReduceConfig, DataProdOutput, DataProdOutputConfig)
from tolteca_datamodels.toltec import open_toltec_kids
from tolteca_kids.sweep_reduce import SweepReduce
from tolteca_kids.block_identify import BlockIdentify
from tolteca_kids.block_create import BlockCreate
from tolteca_kidsproc.reduction import reduce_sweep_samples
from tollan.accessor.xarray import ensure_datatree
from tolteca_kids.sweep import ReducedSweepView
from tolteca_datamodels.toltec.kids.blocks import _find_lo_block_slices

FIXTURES = Path(__file__).resolve().parents[1] / "conformance"
sys.path.insert(0, str(FIXTURES))
from block_data import block_data
from axis_parity import compare_axis_table

ACQ = yaml.safe_load((FIXTURES / "acquisition-v1.yaml").read_text())


def match(actual, expected):
    actual, expected = np.asarray(actual), np.asarray(expected)
    assert actual.shape == expected.shape
    np.testing.assert_array_equal(np.isnan(actual), np.isnan(expected))
    np.testing.assert_array_equal(np.isposinf(actual), np.isposinf(expected))
    np.testing.assert_array_equal(np.isneginf(actual), np.isneginf(expected))
    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-9)


@pytest.mark.parametrize("case", [c for c in ACQ["cases"] if "explicit_blocks" not in c], ids=lambda c: c["id"])
def test_independent_reset_detection(case):
    lo = np.asarray(case["lo_hz"], dtype=float)
    split = case.get("split_resets", True)
    origin = case.get("sample_origin", 0)
    cpp = kr.index_sweep(lo, kr.IndexOptions(split, origin)).block_table
    py = _find_lo_block_slices(lo, split_resets=split)
    assert list(zip(cpp.sample_start, cpp.sample_end)) == [(s.start + origin, s.stop + origin) for s in py]


@pytest.mark.parametrize("nonfinite", [False, True])
def test_independent_dwell_reduction(nonfinite):
    # Revisited LO and a short dwell retain received-sample order. These
    # independent fixture bounds are supplied to Python, never taken from C++.
    lo = np.array([100., 100., 102., 100., 100.])
    spans = [slice(0, 2), slice(2, 3), slice(3, 5)]
    i = np.array([[1., 10.], [3., 30.], [5., 50.], [8., 80.], [10., 100.]])
    q = -i.copy()
    if nonfinite:
        i[1, 0], q[4, 1] = np.nan, np.inf
    index = kr.index_sweep(lo, kr.IndexOptions(False, 40, 100.))
    cpp = kr.SweepReduce()(block_data(index, i, q, [9, 3], [[7., 11.]], 100., [3, 9]))
    with np.errstate(invalid="ignore"):
        py = reduce_sweep_samples(
            xr.DataArray(i[:, ::-1], dims=("sample", "chan")),
            xr.DataArray(q[:, ::-1], dims=("sample", "chan")),
            sample_dim="sample", sample_slices=spans)
    match(cpp.i, py.I.values.T)
    match(cpp.q, py.Q.values.T)
    match(cpp.std_i, py.unc_I.values.T)
    match(cpp.std_q, py.unc_Q.values.T)
    assert cpp.channels == [3, 9]
    assert cpp.acquired == [2, 1, 2]


@pytest.mark.parametrize("block", [0, 1])
def test_reference_axes_and_sweep(tune_path, block):
    channels = [5, 0]  # Caller order must survive all projections.
    with ToltecAcquisition(tune_path) as reader, open_toltec_kids(tune_path) as pyfile:
        native_blocks = NativeBlockIdentify()(reader)
        index = native_blocks.index
        blocks = pyfile.toltec_kids.block_index
        for cpp, py in ((index.block_table, blocks.index),
                        (index.probe_axis, blocks.probe),
                        (index.chan_axis, blocks.chan)):
            assert len(cpp) == py.sizes[next(iter(py.dims))]
            compare_axis_table(cpp, py, index)
        assert len(index.block_table) == 2
        assert len(index.chan_axis) == 1266
        assert len(index.probe_axis) == 354
        samples = native_blocks[block].read(channels)
        cpp = kr.SweepReduce()(samples)
        borrowed = kr.BlockView(index, samples.i, samples.q, channels, blocks=[block])
        cpp_view = kr.SweepReduce()(borrowed)
        tree = ensure_datatree(pyfile.toltec_kids.select_channels(channels))
        BlockIdentify()(tree)
        BlockCreate()(tree)
        SweepReduce()(tree[f"blocks/{block}"])
        py = tree[f"blocks/{block}"].toltec_kids.sweep
        for name, values in (("i", py.I), ("q", py.Q), ("std_i", py.unc_I),
                             ("std_q", py.unc_Q), ("frequency_hz", py.frequency)):
            match(getattr(cpp, name), values.data.T)
            np.testing.assert_array_equal(getattr(cpp_view, name), getattr(cpp, name))
        array = samples.i
        reader.refresh()
    del samples
    gc.collect()
    assert array.shape[1] == 2 and np.isfinite(array).all()
    with pytest.raises(ValueError, match="closed"):
        reader.read(index.samples)


def test_native_fit_matches_cli_and_ecsv(tune_path, kidscpp_cli, tmp_path):
    # This is C++ binding/CLI integration, not an independent Python fit claim.
    channels = [5, 0]
    with ToltecAcquisition(tune_path) as reader:
        native_blocks = NativeBlockIdentify()(reader)
        index = native_blocks.index
        info = reader.info
        data = native_blocks[1].read(channels)
        sweep = kr.SweepReduce()(data)
    fitted = SweepFitter()(sweep)
    threaded = fit(sweep, execution=Execution("thr", 2))
    match(fitted.model_params.parameters, threaded.model_params.parameters)
    assert fitted.model_params.fit_flags == threaded.model_params.fit_flags
    out = tmp_path / "fit.ecsv"
    subprocess.run([str(kidscpp_cli), "--log_level", "off", "fit", str(tune_path), "-o", str(out),
                    "--channels", "5,0", "--blocks", "1"], check=True)
    bound_output = tmp_path / "bound.ecsv"
    DataProdOutput(DataProdOutputConfig(bound_output, probe_output=tmp_path / "probes.ecsv"))(
        info, fitted, FitOptions(), index)
    table = Table.read(out)
    bound_table = Table.read(bound_output)
    for column in table.colnames:
        if column != "fit_seconds":
            match(table[column], bound_table[column])
    model_params = read_model_params_ecsv(out)
    assert len(table) == 2
    assert model_params.channels == fitted.model_params.channels == channels
    assert model_params.model.name == fitted.model_params.model.name
    assert [(p.name, p.unit) for p in model_params.model.parameters] == [
        (p.name, p.unit) for p in fitted.model_params.model.parameters]
    assert model_params.fit_flags == fitted.model_params.fit_flags
    match(model_params.parameters, fitted.model_params.parameters)
    match(model_params.f_out_hz, fitted.model_params.f_out_hz)


def test_native_header_solve_matches_cli(stream_path, kidscpp_cli, tmp_path):
    # Independent Python model inversion is a separate parity milestone.
    channels = [5, 0]
    with ToltecAcquisition(stream_path) as reader:
        native_blocks = NativeBlockIdentify()(reader)
        model_params = native_blocks[0].model_params()
        prepared = kr.TimeStreamSolver(model_params, channels)
        samples = native_blocks[0].read(channels, kr.SampleRange(0, 256))
        # This legacy file omits model_params accumlen. Declare the same explicit
        # test divisor for both consumers; do not infer it from data accumlen.
        assert model_params.accumlen is None
        normalization = kr.iq_normalization(reader.info.accumlen, 524288.)
        result = TimestreamReduce(TimestreamReduceConfig(normalization))(samples, prepared)
        products = DataProdOutput(DataProdOutputConfig(tmp_path / "bound-solved.nc"))
        writer = products.timestream(reader.info, prepared, kr.SampleRange(0, 256), normalization, native_blocks.index)
        writer.append(0, result, samples.time)
        writer.finish()
    with Dataset(tmp_path / "bound-solved.nc") as file:
        match(result.x, file["x"][:])
        match(result.r, file["r"][:])
        np.testing.assert_array_equal(result.flags, file["flags"][:])
    out = tmp_path / "solved.nc"
    subprocess.run([str(kidscpp_cli), "--log_level", "off", "solve", str(stream_path), "-o", str(out),
                    "--channels", "5,0", "--samples", "0", "256",
                    "--model_params_accumlen", "524288"], check=True)
    with Dataset(out) as file:
        match(result.x, file["x"][:])
        match(result.r, file["r"][:])
        np.testing.assert_array_equal(result.flags, file["flags"][:])


def test_bound_blocks_keep_source_alive_and_select_safely(tune_path):
    def identify():
        acquisition = ToltecAcquisition(tune_path)
        return NativeBlockIdentify()(acquisition)

    blocks = identify()
    gc.collect()
    assert len(blocks) == 2
    assert [block.id for block in blocks] == [0, 1]
    assert blocks.last.id == blocks[-1].id == 1
    assert blocks.last_complete.id == 0
    assert blocks.ongoing.id == 1
    with pytest.raises(IndexError):
        blocks[-3]
    with pytest.raises(IndexError):
        blocks[2]
    last = blocks.last
    expected = blocks.read(block=-1, channels=[5, 0])
    # Metadata exported to Python is detached from the immutable bound index.
    index = blocks.index
    assert index is not blocks.index
    del blocks
    gc.collect()
    raw = last.read(channels=[5, 0])
    np.testing.assert_array_equal(raw.i, expected.i)
    np.testing.assert_array_equal(raw.q, expected.q)
    assert raw.blocks == [1]
    assert (raw.samples.begin, raw.samples.end) == (last.samples.begin, last.samples.end)
    params = last.model_params()
    assert params.block == last.id
    assert last.bind_model_params(params).block == last.id
    kr.SweepReduce()(raw)


def test_bound_blocks_obey_explicit_close_and_refresh(tune_path):
    with ToltecAcquisition(tune_path) as acquisition:
        blocks = NativeBlockIdentify()(acquisition)
        block = blocks.last
        raw = block.read(channels=[0])
        acquisition.refresh()
        with pytest.raises(ValueError, match="refresh"):
            block.read()
        with pytest.raises(ValueError, match="refresh"):
            block.model_params()
        current = NativeBlockIdentify()(acquisition).last
        assert acquisition.is_open
    assert not acquisition.is_open
    acquisition.close()
    for read in (current.read, current.model_params, blocks.read):
        with pytest.raises(ValueError, match="closed"):
            read()
    assert (current.samples.begin, current.samples.end) == (raw.samples.begin, raw.samples.end)
    assert block.info.source == current.info.source
    kr.SweepReduce()(raw)
