#!/usr/bin/env python3
"""Validate every output, then measure sequential, randomized process launches.

Requires the Python environment being evaluated (NumPy, xarray, netCDF4) and
an already completed build.py. All output is separate from the input fixture.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import random
import statistics
import subprocess
import sys
import tempfile
from time import perf_counter

HERE = Path(__file__).resolve().parent
BACKENDS = ("xarray", "numpy", "python-eigen", "standalone-eigen")
THREAD_ENV = {name: "1" for name in (
    "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")}
ENV = dict(os.environ, **THREAD_ENV, PYTHONDONTWRITEBYTECODE="1")


def command(backend, path, samples, repeats, output=None, pipeline_repeats=0):
    prefix = ([str(HERE / "build/eigen_bench")] if backend == "standalone-eigen" else
              [sys.executable, str(HERE / "python_worker.py"), backend])
    return (prefix + [str(path), str(samples), str(repeats)] + ([str(output)] if output else [])
            + (["--pipeline-repeats", str(pipeline_repeats)] if pipeline_repeats else []))


def launch(backend, path, samples, repeats, output=None, pipeline_repeats=0):
    start = perf_counter()
    proc = subprocess.run(command(backend, path, samples, repeats, output, pipeline_repeats),
                          env=ENV, text=True, capture_output=True)
    wall_ms = (perf_counter() - start) * 1000
    if proc.returncode:
        raise RuntimeError(f"{backend} failed: {proc.stderr}")
    result = json.loads(proc.stdout)
    result["process_wall_ms"] = wall_ms
    result["requested_samples"] = samples
    return result


def stats(values):
    quartiles = statistics.quantiles(values, n=4) if len(values) > 1 else [values[0]] * 3
    return {"n": len(values), "median": statistics.median(values),
            "min": min(values), "max": max(values), "q25": quartiles[0], "q75": quartiles[2]}


def validate(path, invalid_path):
    # Import the scientific stack in the parent only for validation. This is
    # outside every measured child; worker processes always start fresh.
    import numpy as np
    import python_worker as worker

    i, q, m, meta = worker.load(path, 0)
    c = worker.prepare(m, meta["iq_norm"])
    # Independent complex formulation of the staged real-valued inverse.
    baseline = c[0] + 1j * c[1]
    gain = m["normI"] + 1j * m["normQ"]
    z = ((i.data + 1j * q.data) / meta["iq_norm"] - baseline) / gain
    expected_complex = (1 + 1j * m["A"]) / (2 * m["Qc"] * z)
    expected = np.stack((expected_complex.imag, expected_complex.real))
    if not np.isfinite(expected).all():
        raise AssertionError("reference is not finite; fixture is unsuitable")
    reference = np.stack(worker.staged(i.data, q.data, c, meta["iq_norm"]))
    comparisons = {}
    with tempfile.TemporaryDirectory(prefix="validate-", dir=HERE / "build") as tmp:
        for backend in BACKENDS:
            output = Path(tmp) / f"{backend}.bin"
            launch(backend, path, 0, 1, output)
            actual = np.fromfile(output, dtype=np.float64).reshape(expected.shape)
            if not np.isfinite(actual).all():
                raise AssertionError(f"{backend} produced nonfinite outputs")
            np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=1e-15)
            np.testing.assert_allclose(actual, reference, rtol=1e-10, atol=1e-15)
            error = abs(actual - expected)
            comparisons[backend] = {
                "values_checked": actual.size,
                "max_absolute_error_complex_reference": float(error.max()),
                "max_absolute_error_numpy_staged": float(abs(actual-reference).max()),
                "x_range": [float(actual[0].min()), float(actual[0].max())],
                "r_range": [float(actual[1].min()), float(actual[1].max())],
            }
    rejected = []
    if invalid_path:
        for backend in BACKENDS:
            proc = subprocess.run(command(backend, invalid_path, 16, 1),
                                  env=ENV, capture_output=True, text=True)
            if not proc.returncode or "invalid calibration" not in proc.stderr:
                raise AssertionError(f"{backend} did not reject zero model calibration: {proc.stderr}")
            rejected.append(backend)
    return dict(meta, atol=1e-15, rtol=1e-10, comparisons=comparisons,
                invalid_fixture=str(invalid_path) if invalid_path else None,
                invalid_calibration_rejected=rejected)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("--invalid-fixture", type=Path)
    parser.add_argument("--samples", default="128,1024,0")
    parser.add_argument("--fresh-runs", type=int, default=7)
    parser.add_argument("--warm-sessions", type=int, default=3)
    parser.add_argument("--kernel-repeats", type=int, default=16,
                        help="first discarded, remainder measured per warm session")
    parser.add_argument("--pipeline-repeats", type=int, default=5)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.fresh_runs < 1 or args.warm_sessions < 1 or args.kernel_repeats < 2 or args.pipeline_repeats < 1:
        parser.error("need >=1 process/session/pipeline repeat and >=2 kernel repeats")
    args.file = args.file.resolve()
    counts = [int(s) for s in args.samples.split(",")]
    if any(s < 0 for s in counts):
        parser.error("sample counts must be nonnegative")
    print("Validating full-file outputs and calibration rejection...", flush=True)
    validation = validate(args.file, args.invalid_fixture)
    print(f"Validated {validation['samples']} samples x {validation['channels']} channels in all four paths.", flush=True)
    if any(s > validation["available_samples"] for s in counts):
        parser.error("sample count exceeds fixture")
    rng = random.Random(20261004)
    jobs = [(count, backend) for count in counts for backend in BACKENDS]
    fresh, warm = [], []
    # Sequential children only: never run competing timing jobs in parallel.
    # Validation and hashing/reading mean this is warm OS cache, cold processes.
    for repeat in range(args.fresh_runs):
        order = jobs.copy(); rng.shuffle(order)
        for count, backend in order:
            fresh.append(launch(backend, args.file, count, 1))
        print(f"Fresh-process round {repeat+1}/{args.fresh_runs}", flush=True)
    for repeat in range(args.warm_sessions):
        order = jobs.copy(); rng.shuffle(order)
        for count, backend in order:
            warm.append(launch(backend, args.file, count, args.kernel_repeats,
                               pipeline_repeats=args.pipeline_repeats))
        print(f"Resident-kernel round {repeat+1}/{args.warm_sessions}", flush=True)
    summaries = []
    for count, backend in jobs:
        fs = [r for r in fresh if (r["requested_samples"], r["backend"]) == (count, backend)]
        ws = [r for r in warm if (r["requested_samples"], r["backend"]) == (count, backend)]
        row = {"backend": backend, "samples": fs[0]["samples"], "channels": fs[0]["channels"]}
        for key in ("process_wall_ms", "first_ready_ms", "read_ms", "prepare_ms", "maxrss_native"):
            row[key] = stats([r[key] for r in fs])
        if "import_ms" in fs[0]:
            row["import_ms"] = stats([r["import_ms"] for r in fs])
        row["first_solve_ms"] = stats([r["solve_ms"][0] for r in fs])
        row["resident_solve_ms"] = stats([v for r in ws for v in r["solve_ms"][1:]])
        row["resident_session_medians_ms"] = [statistics.median(r["solve_ms"][1:]) for r in ws]
        row["resident_pipeline_ms"] = stats([p["total_ms"] for r in ws for p in r["resident_pipeline"]])
        row["resident_read_ms"] = stats([p["read_ms"] for r in ws for p in r["resident_pipeline"]])
        summaries.append(row)
    report = {
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "scope": "header-calibrated timestream x/r inverse; no fitting, PSD, scientific QA or output NetCDF",
        "cache": "warm OS file cache; fresh processes for process latency; resident arrays for kernel latency",
        "timing_unit": "milliseconds", "maxrss_unit": "bytes" if sys.platform == "darwin" else "KiB",
        "host": {"platform": platform.platform(), "machine": platform.machine(),
                 "processor": platform.processor(), "logical_cpus": os.cpu_count()},
        "python_executable": sys.executable, "thread_environment": THREAD_ENV,
        "file": {"path": str(args.file), "size_bytes": args.file.stat().st_size, "sha256": digest(args.file)},
        "source_sha256": {p.name: digest(p) for p in sorted(HERE.iterdir()) if p.suffix in (".cpp", ".py")},
        "build": json.loads((HERE / "build/build.json").read_text()),
        "validation": validation,
        "config": {"samples": counts, "fresh_runs": args.fresh_runs, "warm_sessions": args.warm_sessions,
                   "kernel_repeats": args.kernel_repeats, "pipeline_repeats": args.pipeline_repeats,
                   "schedule_seed": 20261004},
        "summary": summaries, "fresh_runs": fresh, "resident_runs": warm,
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print("\nSamples  Backend              Process ms  Read ms  Resident solve ms")
    for row in summaries:
        print(f"{row['samples']:7d}  {row['backend']:20s} "
              f"{row['process_wall_ms']['median']:10.2f} "
              f"{row['read_ms']['median']:8.2f} {row['resident_solve_ms']['median']:18.3f}")
    print(f"Saved {args.output}")


if __name__ == "__main__":
    main()
