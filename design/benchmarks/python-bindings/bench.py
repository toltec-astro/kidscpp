"""Resident sweep operations, including the explicit integer-to-float boundary.

Run with an installed Kidscpp package and independent Tolteca on PYTHONPATH.
No file opening, imports, fitting, or multi-process startup is inside the timer.
"""
import argparse
from datetime import datetime, timezone
import importlib.metadata
import json
from pathlib import Path
import platform
import time

import numpy as np
import xarray as xr
import kidscpp
from kidscpp import reduction as kr
from kidscpp.io import ToltecReader
from tolteca_datamodels.toltec.kids import SweepReducer
from tolteca_datamodels.toltec.kids.sweep import ReducedSweepView


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=21)
    args = parser.parse_args()
    if args.repeats < 3:
        parser.error("--repeats must be at least 3")
    with ToltecReader(args.input) as reader:
        index = reader.index()
        block = len(index.block_table) - 1
        window = kr.SampleRange(int(index.block_table.sample_start[block]), int(index.block_table.sample_end[block]))
        plan = kr.prepare_sweep(index, reader.info.channels, selected_blocks=[block], grouping=kr.SweepGrouping.dwell)
        samples = reader.read(window)
        tones, center = reader.tone_hz(), reader.info.lo_center_hz
        lo = reader.lo_hz()[window.begin:window.end]
    i, q = samples.i, samples.q
    # Explicitly verify that the reference acquisition contains integer samples.
    ii, qi = i.astype(np.int32), q.astype(np.int32)
    np.testing.assert_array_equal(ii, i)
    np.testing.assert_array_equal(qi, q)
    # Python bounds come from LO transitions, never the native plan.
    edges = np.r_[0, np.flatnonzero(np.diff(lo)) + 1, len(lo)]
    spans = [slice(int(a), int(b)) for a, b in zip(edges[:-1], edges[1:])]
    floats = [xr.DataArray(a, dims=("sample", "chan")) for a in (i, q)]
    integers = [xr.DataArray(a, dims=("sample", "chan")) for a in (ii, qi)]
    reducer = SweepReducer()

    def cpp_float():
        return kr.reduce_sweep(i, q, plan, tones, center, sample_window=window)

    def cpp_integer_conversion():
        return kr.reduce_sweep(np.ascontiguousarray(ii, dtype=float), np.ascontiguousarray(qi, dtype=float),
                              plan, tones, center, sample_window=window)

    def python_float():
        return reducer.reduce_samples(*floats, sample_dim="sample", sample_slices=spans)

    def python_integer():
        return reducer.reduce_samples(*integers, sample_dim="sample", sample_slices=spans)

    expected = ReducedSweepView(python_float())
    for cpp in (cpp_float(), cpp_integer_conversion()):
        for name, value in (("i", expected.I), ("q", expected.Q), ("std_i", expected.unc_I), ("std_q", expected.unc_Q)):
            np.testing.assert_allclose(getattr(cpp, name), value.values.T, rtol=1e-12, atol=1e-9)
    tasks = {"native_float64": cpp_float, "native_int32_with_conversion": cpp_integer_conversion,
             "tolteca_float64": python_float, "tolteca_int32": python_integer}
    timings = {name: [] for name in tasks}
    for fn in tasks.values():
        for _ in range(3):
            fn()
    # Alternate order to reduce drift bias. Destroy each result after timing.
    for iteration in range(args.repeats):
        for name in list(tasks)[::1 if iteration % 2 else -1]:
            start = time.perf_counter_ns()
            result = tasks[name]()
            timings[name].append((time.perf_counter_ns() - start) / 1e6)
            del result
    report = {
        "timestamp": datetime.now(timezone.utc).isoformat(), "input": args.input.name,
        "scope": "resident final sweep block, population uncertainty, all channels; imports/I/O/plan setup excluded",
        "host": platform.platform(), "processor": platform.processor(), "python": platform.python_version(),
        "numpy": np.__version__, "xarray": xr.__version__,
        "tolteca": importlib.metadata.version("tolteca"),
        "native": kidscpp.build_info(), "shape": list(i.shape), "bins": len(spans),
        "repeats": args.repeats, "warmups": 3,
        "milliseconds": {name: {"median": float(np.median(v)), "min": min(v), "p95": float(np.percentile(v, 95)),
                                "samples": v} for name, v in timings.items()},
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({name: entry["median"] for name, entry in report["milliseconds"].items()}, indent=2))


if __name__ == "__main__":
    main()
