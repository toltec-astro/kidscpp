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
from kidscpp import reduction as kr
from kidscpp.io import ToltecReader, read_calibration_ecsv
from kidscpp.fitting import fit, Execution
from tolteca_datamodels.toltec import open_toltec
from tolteca_datamodels.toltec.kids import SweepReducer
from tolteca_datamodels.toltec.kids.sweep import ReducedSweepView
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
    plan = kr.prepare_sweep(index, [9, 3], [3, 9], grouping=kr.SweepGrouping.dwell)
    cpp = kr.reduce_sweep(i, q, plan, np.array([[7., 11.]]), 100., uncertainty)
    with np.errstate(invalid="ignore"):
        py = ReducedSweepView(SweepReducer(compute_uncertainty=uncertainty).reduce_samples(
            xr.DataArray(i[:, ::-1], dims=("sample", "chan")),
            xr.DataArray(q[:, ::-1], dims=("sample", "chan")),
            sample_dim="sample", sample_slices=spans))
    match(cpp.i, py.I.values.T)
    match(cpp.q, py.Q.values.T)
    if uncertainty:
        match(cpp.std_i, py.unc_I.values.T)
        match(cpp.std_q, py.unc_Q.values.T)
    assert cpp.plan.channels == [3, 9]
    assert cpp.acquired == [2, 1, 2]


@pytest.mark.parametrize("block", [0, 1])
def test_reference_axes_and_sweep(tune_path, block):
    channels = [5, 0]  # Caller order must survive all projections.
    with ToltecReader(tune_path) as reader, open_toltec(tune_path) as pyfile:
        index = reader.index()
        blocks = pyfile.toltec_kids.blocks
        for cpp, py in ((index.block_table, blocks.block_table),
                        (index.probe_axis, blocks.probe_axis_table),
                        (index.chan_axis, blocks.chan_axis_table)):
            assert len(cpp) == len(py)
            assert set(cpp.units) == set(py.colnames)
            for col, unit in cpp.units.items():
                pycol = py[col]
                np.testing.assert_array_equal(getattr(cpp, col), getattr(pycol, "value", pycol))
                assert u.Unit(unit or "") == u.Unit(getattr(pycol, "unit", None) or "")
        assert len(index.block_table) == 2
        assert len(index.chan_axis) == 1266
        assert len(index.probe_axis) == 354
        plan = kr.prepare_sweep(index, reader.info.channels, channels,
                                selected_blocks=[block], grouping=kr.SweepGrouping.dwell)
        window = kr.SampleRange(int(index.block_table.sample_start[block]), int(index.block_table.sample_end[block]))
        samples = reader.read(window)
        cpp = kr.reduce_sweep(samples.i, samples.q, plan, reader.tone_hz(), reader.info.lo_center_hz,
                              sample_window=window)
        tree = pyfile.toltec_kids.select_channels(channels).toltec_kids.tree
        SweepReducer()(tree, parent_namespace=f"blocks/{block}")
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
        index = reader.index()
        plan = kr.prepare_sweep(index, reader.info.channels, channels, selected_blocks=[1])
        window = kr.SampleRange(int(index.block_table.sample_start[1]), int(index.block_table.sample_end[1]))
        data = reader.read(window)
        sweep = kr.reduce_sweep(data.i, data.q, plan, reader.tone_hz(), reader.info.lo_center_hz,
                               sample_window=window)
    fitted = fit(sweep)
    threaded = fit(sweep, execution=Execution("thr", 2))
    match(fitted.calibration.parameters, threaded.calibration.parameters)
    assert fitted.calibration.fit_flags == threaded.calibration.fit_flags
    out = tmp_path / "fit.ecsv"
    subprocess.run([str(kidscpp_cli), "--log-level", "off", "fit", str(tune_path), "-o", str(out),
                    "--channels", "5,0", "--blocks", "1"], check=True)
    table = Table.read(out)
    calibration = read_calibration_ecsv(out)
    assert len(table) == 2
    assert calibration.channels == fitted.calibration.channels == channels
    assert calibration.model.name == fitted.calibration.model.name
    assert [(p.name, p.unit) for p in calibration.model.parameters] == [
        (p.name, p.unit) for p in fitted.calibration.model.parameters]
    assert calibration.fit_flags == fitted.calibration.fit_flags
    match(calibration.parameters, fitted.calibration.parameters)
    match(calibration.f_out_hz, fitted.calibration.f_out_hz)


def test_native_header_solve_matches_cli(stream_path, kidscpp_cli, tmp_path):
    # Independent Python model inversion is a separate parity milestone.
    channels = [5, 0]
    with ToltecReader(stream_path) as reader:
        calibration = reader.header_calibration()
        prepared = kr.prepare_calibration(calibration, channels)
        samples = reader.read(kr.SampleRange(0, 256), channels)
        # This legacy file omits calibration accumlen. Declare the same explicit
        # test divisor for both consumers; do not infer it from data accumlen.
        assert calibration.accumlen is None
        normalization = kr.iq_normalization(reader.info.accumlen, 524288.)
        result = kr.solve_timestream(samples.i, samples.q, prepared, normalization)
    out = tmp_path / "solved.nc"
    subprocess.run([str(kidscpp_cli), "--log-level", "off", "solve", str(stream_path), "-o", str(out),
                    "--channels", "5,0", "--samples", "0", "256",
                    "--calibration-accumlen", "524288"], check=True)
    with Dataset(out) as file:
        match(result.x, file["x"][:])
        match(result.r, file["r"][:])
        np.testing.assert_array_equal(result.flags, file["flags"][:])
