#!/usr/bin/env python3
"""xarray ingestion, with labeled, NumPy, or in-process Eigen arithmetic.

This intentionally uses the current solver's staged operations, not a Python
per-sample loop or the proposed algebraically simplified inverse. No Dask.
"""
from time import perf_counter

ENTRY = perf_counter()
import argparse
import ctypes
from functools import cache
import json
from pathlib import Path
import resource
import sys

IMPORT_BEGIN = perf_counter()
import numpy as np
import xarray as xr
import netCDF4

IMPORT_MS = (perf_counter() - IMPORT_BEGIN) * 1000
HERE = Path(__file__).resolve().parent
REQUIRED = ("f_in", "fp", "Qr", "Qc", "fr", "A", "normI", "normQ",
            "slopeI", "slopeQ", "interceptI", "interceptQ")


def load(path, samples):
    with xr.open_dataset(path, engine="netcdf4", decode_cf=False,
                         mask_and_scale=False, cache=False) as ds:
        raw_i, raw_q = ds["Data.Toltec.Is"], ds["Data.Toltec.Qs"]
        if raw_i.ndim != 2 or raw_i.shape != raw_q.shape:
            raise ValueError("I/Q dimensions must match (sample, channel)")
        kind = ds["Header.Toltec.ObsType"].item()
        if 2 <= kind <= 4:
            raise ValueError("sweep input is not supported")
        available, channels = raw_i.shape
        samples = samples or available
        if not 0 < samples <= available or not channels:
            raise ValueError("sample count is outside the file")
        iq_norm = float(ds["Header.Toltec.AccumLen"].item()) / (1 << 19)
        if ds["Header.Toltec.ObsNum"].item() <= 10899 and ds["Header.Toltec.Master"].item() != 3:
            iq_norm = 1.
        raw_names = ds["Header.Toltec.ModelParamsHeader"].values
        names = [row.tobytes().split(b"\0", 1)[0].decode("ascii").strip()
                 for row in raw_names]
        values = ds["Header.Toltec.ModelParams"].values
        if raw_names.ndim != 2 or values.shape != (1, len(names), channels):
            raise ValueError("benchmark requires one model block with matching channels")
        if len(set(names)) != len(names):
            raise ValueError("duplicate model parameter name")
        model = dict(zip(names, values[0], strict=True))
        # Convert both implementations to the same row-major float64 buffers.
        # .values forces backend I/O inside this timer, not during solving.
        dims = ("sample", "channel")
        coords = {"channel": np.arange(channels)}
        i = xr.DataArray(np.ascontiguousarray(raw_i.isel({raw_i.dims[0]: slice(0, samples)}).values,
                                             dtype=np.float64), dims=dims, coords=coords)
        q = xr.DataArray(np.ascontiguousarray(raw_q.isel({raw_q.dims[0]: slice(0, samples)}).values,
                                             dtype=np.float64), dims=dims, coords=coords)
        meta = {"samples": samples, "channels": channels, "available_samples": available,
                "flagged_channels": int(np.count_nonzero(model.get("flag", []))),
                "sample_rate_hz": float(ds["Header.Toltec.SampleFreq"].item()),
                "iq_norm": iq_norm}
    return i, q, model, meta


def prepare(model, iq_norm):
    if not np.isfinite(iq_norm) or iq_norm <= 0:
        raise ValueError("invalid accumulation normalization")
    if not all(np.isfinite(model[name]).all() for name in REQUIRED):
        raise ValueError("nonfinite model parameters")
    gi, gq = model["normI"], model["normQ"]
    norm2 = gi * gi + gq * gq
    if any(np.any(a <= 0) for a in (norm2, model["Qc"], model["Qr"], model["fr"])):
        raise ValueError("invalid calibration: zero/nonpositive gain, Qc, Qr or fr")
    df = model["f_in"] - model["fp"]
    return np.ascontiguousarray(np.stack([
        model["interceptI"] + df * model["slopeI"],
        model["interceptQ"] + df * model["slopeQ"],
        gi, gq, norm2, model["Qc"], model["A"],
    ]))


def staged(i, q, c, iq_norm):
    """Identical operator order for xarray and NumPy; Eigen fuses expressions."""
    mi, mq, gi, gq, norm2, qc, a = c
    di = i / iq_norm - mi
    dq = q / iq_norm - mq
    u = (di * gi + dq * gq) / norm2
    v = (dq * gi - di * gq) / norm2
    denom = (u * u + v * v) * qc * 2.
    return (u * a - v) / denom, (v * a + u) / denom


def make_solver(backend, i, q, c, iq_norm):
    if backend == "xarray":
        rows = [xr.DataArray(row, dims=("channel",), coords={"channel": i.channel}) for row in c]
        return lambda: staged(i, q, rows, iq_norm)
    if backend == "numpy":
        return lambda: staged(i.data, q.data, c, iq_norm)
    lib = eigen_library()

    def solve():
        x, r = np.empty(i.shape), np.empty(i.shape)
        status = lib.kidscpp_bench_solve(i.data, q.data, c, iq_norm, *i.shape, x, r)
        if status:
            raise RuntimeError(f"Eigen kernel failed with status {status}")
        return x, r

    return solve


@cache
def eigen_library():
    library = HERE / "build" / ("libeigen_bench.dylib" if sys.platform == "darwin" else "libeigen_bench.so")
    lib = ctypes.CDLL(str(library))
    array = np.ctypeslib.ndpointer(dtype=np.float64, ndim=2, flags="C_CONTIGUOUS")
    lib.kidscpp_bench_solve.argtypes = [array, array, array, ctypes.c_double,
                                      ctypes.c_ssize_t, ctypes.c_ssize_t, array, array]
    lib.kidscpp_bench_solve.restype = ctypes.c_int
    return lib


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("backend", choices=("xarray", "numpy", "python-eigen"))
    parser.add_argument("file", type=Path)
    parser.add_argument("samples", type=int, help="0 for entire file")
    parser.add_argument("repeats", type=int)
    parser.add_argument("output", type=Path, nargs="?")
    parser.add_argument("--pipeline-repeats", type=int, default=0)
    args = parser.parse_args()
    if args.repeats < 1 or args.pipeline_repeats < 0:
        parser.error("repeats must be positive and pipeline repeats nonnegative")
    a = perf_counter()
    i, q, model, meta = load(args.file, args.samples)
    b = perf_counter()
    c = prepare(model, meta["iq_norm"])
    solve = make_solver(args.backend, i, q, c, meta["iq_norm"])
    end_prepare = perf_counter()
    timings, witness = [], 0.
    # Reject mismatched coordinates instead of silently intersecting channels.
    with xr.set_options(arithmetic_join="exact"):
        for repeat in range(args.repeats):
            start = perf_counter()
            x, r = solve()
            end = perf_counter()
            timings.append((end - start) * 1000)
            if repeat == 0:
                first_ready_ms = (end - ENTRY) * 1000
            witness += float(np.asarray(x).flat[(repeat * 997) % i.size])
            if repeat == args.repeats - 1 and args.output:
                with args.output.open("wb") as stream:
                    np.asarray(x).tofile(stream)
                    np.asarray(r).tofile(stream)
            # Deallocation of result buffers is outside kernel timing in both languages.
            del x, r
    del i, q, model, c, solve
    pipeline = []
    for _ in range(args.pipeline_repeats):
        t0 = perf_counter()
        i, q, model, _meta = load(args.file, args.samples)
        t1 = perf_counter()
        c = prepare(model, meta["iq_norm"])
        solve = make_solver(args.backend, i, q, c, meta["iq_norm"])
        t2 = perf_counter()
        with xr.set_options(arithmetic_join="exact"):
            x, r = solve()
        t3 = perf_counter()
        pipeline.append({"read_ms": (t1-t0)*1000, "prepare_ms": (t2-t1)*1000,
                         "solve_ms": (t3-t2)*1000, "total_ms": (t3-t0)*1000})
        witness += float(np.asarray(x).flat[0])
        del i, q, model, c, solve, x, r
    if not np.isfinite(witness):
        raise ValueError("nonfinite output witness")
    print(json.dumps(dict(meta, backend=args.backend, import_ms=IMPORT_MS,
                          read_ms=(b-a)*1000, prepare_ms=(end_prepare-b)*1000,
                          first_ready_ms=first_ready_ms, solve_ms=timings, witness=witness,
                          resident_pipeline=pipeline,
                          maxrss_native=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                          versions={"python": sys.version.split()[0], "numpy": np.__version__,
                                    "xarray": xr.__version__, "netCDF4": netCDF4.__version__,
                                    "netcdf_c": netCDF4.getlibversion()}), allow_nan=False))


if __name__ == "__main__":
    main()
