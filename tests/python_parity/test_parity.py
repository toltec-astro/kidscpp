"""Independent Python/C++ comparisons; no substitute Python algorithms here.

The tests deliberately import the installed Tolteca implementation. Full rolling
status, frequency coalescing, fitting and calibrated I/Q inversion are not yet
available as matching Python contract operations; native fixtures cover those.
"""
from pathlib import Path
import gc
import subprocess

import numpy as np
import pytest
import xarray as xr
import yaml
from astropy import units as u
from astropy.table import Table
from netCDF4 import Dataset
from kidscpp import reduce as kr
from kidscpp.io import ToltecReader, read_model_params_ecsv
from kidscpp.fitting import fit, Execution, FitOptions
from kidscpp.workflow import (BlockIdentify as NativeBlockIdentify, SweepFitter,
    TimestreamReduce, TimestreamReduceConfig, DataProdOutput, DataProdOutputConfig)
from tolteca_datamodels.toltec import open_toltec_kids
from tolteca_kids.sweep_reduce import SweepReduce
from tolteca_kids.block_identify import BlockIdentify
from tolteca_kidsproc.reduction import reduce_sweep_samples
from tollan.accessor.xarray import ensure_datatree
from tolteca_kids.sweep import ReducedSweepView
from tolteca_datamodels.toltec.kids.blocks import _find_lo_block_slices

FIXTURES = Path(__file__).resolve().parents[1] / "conformance"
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
@pytest.mark.parametrize("uncertainty", [False, True])
def test_independent_dwell_reduction(nonfinite, uncertainty):
    # Revisited LO and a short dwell retain received-sample order. These
    # independent fixture bounds are supplied to Python, never taken from C++.
    lo = np.array([100., 100., 102., 100., 100.])
    spans = [slice(0, 2), slice(2, 3), slice(3, 5)]
    i = np.array([[1., 10.], [3., 30.], [5., 50.], [8., 80.], [10., 100.]])
    q = -i.copy()
    if nonfinite:
        i[1, 0], q[4, 1] = np.nan, np.inf
    index = kr.index_sweep(lo, kr.IndexOptions(False, 40, 100.))
    reduce = kr.SweepReduce(kr.SweepReduceConfig(channels=[3, 9], grouping=kr.SweepGrouping.dwell, uncertainty=uncertainty))
    cpp = reduce(i, q, index, [9, 3], np.array([[7., 11.]]), 100.)
    with np.errstate(invalid="ignore"):
        py = reduce_sweep_samples(
            xr.DataArray(i[:, ::-1], dims=("sample", "chan")),
            xr.DataArray(q[:, ::-1], dims=("sample", "chan")),
            sample_dim="sample", sample_slices=spans, compute_uncertainty=uncertainty)
    match(cpp.i, py.I.values.T)
    match(cpp.q, py.Q.values.T)
    if uncertainty:
        match(cpp.std_i, py.unc_I.values.T)
        match(cpp.std_q, py.unc_Q.values.T)
    assert cpp.channels == [3, 9]
    assert cpp.acquired == [2, 1, 2]


@pytest.mark.parametrize("block", [0, 1])
def test_reference_axes_and_sweep(tune_path, block):
    channels = [5, 0]  # Caller order must survive all projections.
    with ToltecReader(tune_path) as reader, open_toltec_kids(tune_path) as pyfile:
        snapshot = NativeBlockIdentify()(reader)
        index = snapshot.index
        blocks = pyfile.toltec_kids.block_index
        for cpp, py in ((index.block_table, blocks.index),
                        (index.probe_axis, blocks.probe),
                        (index.chan_axis, blocks.chan)):
            assert len(cpp) == py.sizes[next(iter(py.dims))]
            assert set(cpp.units) == set(py.variables)
            for col, unit in cpp.units.items():
                pycol = py[col]
                np.testing.assert_array_equal(getattr(cpp, col), pycol.values)
                assert u.Unit(unit or "") == u.Unit(pycol.attrs.get("units") or "")
        assert len(index.block_table) == 2
        assert len(index.chan_axis) == 1266
        assert len(index.probe_axis) == 354
        reduce = kr.SweepReduce(kr.SweepReduceConfig(channels=channels, blocks=[block], grouping=kr.SweepGrouping.dwell))
        window = kr.SampleRange(int(index.block_table.sample_start[block]), int(index.block_table.sample_end[block]))
        samples = reader.read(window)
        cpp = reduce(samples.i, samples.q, index, reader.info.channels, reader.tone_hz(), reader.info.lo_center_hz,
                              sample_window=window)
        tree = ensure_datatree(pyfile.toltec_kids.select_channels(channels))
        BlockIdentify()(tree)
        SweepReduce()(tree[f"blocks/{block}"])
        py = tree[f"blocks/{block}"].toltec_kids.sweep
        for name, values in (("i", py.I), ("q", py.Q), ("std_i", py.unc_I),
                             ("std_q", py.unc_Q), ("frequency_hz", py.frequency)):
            match(getattr(cpp, name), values.data.T)
        array = samples.i
        reader.refresh()
    del samples
    gc.collect()
    assert array.shape[1] == 633 and np.isfinite(array).all()
    with pytest.raises(ValueError, match="closed"):
        reader.read(index.samples)


def test_native_fit_matches_cli_and_ecsv(tune_path, kidscpp_cli, tmp_path):
    # This is C++ binding/CLI integration, not an independent Python fit claim.
    channels = [5, 0]
    with ToltecReader(tune_path) as reader:
        snapshot = NativeBlockIdentify()(reader)
        index = snapshot.index
        reduce = kr.SweepReduce(kr.SweepReduceConfig(channels=channels, blocks=[1]))
        window = kr.SampleRange(int(index.block_table.sample_start[1]), int(index.block_table.sample_end[1]))
        info = reader.info
        data = reader.read(window)
        sweep = reduce(data.i, data.q, index, reader.info.channels, reader.tone_hz(), reader.info.lo_center_hz,
                               sample_window=window)
    fitted = SweepFitter()(sweep)
    threaded = fit(sweep, execution=Execution("thr", 2))
    match(fitted.model_params.parameters, threaded.model_params.parameters)
    assert fitted.model_params.fit_flags == threaded.model_params.fit_flags
    out = tmp_path / "fit.ecsv"
    subprocess.run([str(kidscpp_cli), "--log-level", "off", "fit", str(tune_path), "-o", str(out),
                    "--channels", "5,0", "--blocks", "1"], check=True)
    bound_output = tmp_path / "bound.ecsv"
    DataProdOutput(DataProdOutputConfig(bound_output, probe_output=tmp_path / "probes.ecsv"))(
        info, fitted, FitOptions(), snapshot.status, index)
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
    with ToltecReader(stream_path) as reader:
        snapshot = NativeBlockIdentify()(reader)
        model_params = reader.model_params_table()
        prepared = kr.TimeStreamSolver(model_params, channels)
        samples = reader.read(kr.SampleRange(0, 256), channels)
        # This legacy file omits model_params accumlen. Declare the same explicit
        # test divisor for both consumers; do not infer it from data accumlen.
        assert model_params.accumlen is None
        normalization = kr.iq_normalization(reader.info.accumlen, 524288.)
        result = TimestreamReduce(TimestreamReduceConfig(normalization))(samples.i, samples.q, prepared)
        products = DataProdOutput(DataProdOutputConfig(tmp_path / "bound-solved.nc"))
        writer = products.timestream(reader.info, prepared, kr.SampleRange(0, 256), normalization, snapshot.index)
        writer.append(0, result, samples.time)
        writer.finish()
    with Dataset(tmp_path / "bound-solved.nc") as file:
        match(result.x, file["x"][:])
        match(result.r, file["r"][:])
        np.testing.assert_array_equal(result.flags, file["flags"][:])
    out = tmp_path / "solved.nc"
    subprocess.run([str(kidscpp_cli), "--log-level", "off", "solve", str(stream_path), "-o", str(out),
                    "--channels", "5,0", "--samples", "0", "256",
                    "--model-params-accumlen", "524288"], check=True)
    with Dataset(out) as file:
        match(result.x, file["x"][:])
        match(result.r, file["r"][:])
        np.testing.assert_array_equal(result.flags, file["flags"][:])
