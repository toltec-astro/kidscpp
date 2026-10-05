#!/usr/bin/env python3
"""Measure startup anchors for optimistic Python estimates, not new reducers."""
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import random
import subprocess
import sys
from time import perf_counter

from import_audit import ENV, SCIENTIFIC, child_code, stats

HERE = Path(__file__).resolve().parent
CPP = HERE.parents[3]
NATIVE = HERE / "build/native"
REP = CPP.parent / "python/toltec_astro_dev/run/data_lmt/toltec/tcs/toltec0/toltec0_145609_000_0001_2025_10_31_09_26_59_tune.nc"
FILES = [Path(f["path"]) for f in json.loads(
    (HERE / "results/2026-10-04-macos-arm64.json").read_text())["files"]]
REPEATS, BURSTS = 9, 5


def command(case, file):
    if case == "native":
        return [str(NATIVE), str(file), "1"]
    if case == "python_exec_native":
        # Replace this process; no daemon, IPC protocol, or extra resident parent.
        return [sys.executable, "-c", "import os, sys; os.execv(sys.argv[1], sys.argv[1:])",
                str(NATIVE), str(file), "1"]
    stages = SCIENTIFIC if case == "xarray_imports_only" else [
        ("numpy", "import numpy as np"), ("netCDF4", "import netCDF4")]
    return [sys.executable, "-c", child_code(stages)]


def launch(case, file, epoch=None):
    cmd = command(case, file)
    start = perf_counter()
    result = subprocess.run(cmd, env=ENV, text=True, capture_output=True,
                            timeout=60, check=True)
    end = perf_counter()
    return dict(case=case, process_wall_ms=(end-start)*1000,
                launch_offset_ms=(start-epoch)*1000 if epoch else 0,
                finish_offset_ms=(end-epoch)*1000 if epoch else (end-start)*1000,
                file=str(file) if case in ("native", "python_exec_native") else None,
                child=json.loads(result.stdout))


def main():
    assert len(FILES) == 13 and all(f.is_file() for f in FILES)
    cases = ["native", "python_exec_native", "numpy_netcdf_imports_only", "xarray_imports_only"]
    rng = random.Random(20261004)
    singles, bursts = [], []
    for trial in range(REPEATS):
        order = cases.copy(); rng.shuffle(order)
        for case in order:
            singles.append(dict(trial=trial, **launch(case, REP)))
        print(f"Startup round {trial+1}/{REPEATS}", flush=True)
    for trial in range(BURSTS):
        order = cases.copy(); rng.shuffle(order)
        for case in order:
            files = FILES.copy(); rng.shuffle(files)
            with ThreadPoolExecutor(max_workers=13) as pool:
                epoch = perf_counter()
                futures = [pool.submit(launch, case, f, epoch) for f in files]
                jobs = [f.result() for f in futures]
            bursts.append(dict(case=case, trial=trial, jobs=jobs,
                               makespan_ms=max(j["finish_offset_ms"] for j in jobs),
                               launch_spread_ms=max(j["launch_offset_ms"] for j in jobs)
                                 - min(j["launch_offset_ms"] for j in jobs)))
        print(f"Burst round {trial+1}/{BURSTS}", flush=True)
    summary = {}
    for case in cases:
        rows = [r for r in singles if r["case"] == case]
        summary[case] = dict(single_ms=stats([r["process_wall_ms"] for r in rows]),
                            burst_ms=stats([r["makespan_ms"] for r in bursts if r["case"] == case]))
        if "import_ms" in rows[0]["child"]:
            summary[case]["import_ms"] = stats([r["child"]["import_ms"] for r in rows])
    sources = [Path(__file__), HERE / "import_audit.py", HERE / "native.cpp", NATIVE]
    report = dict(created_utc=datetime.now(timezone.utc).isoformat(), python=sys.version,
                  environment={k:ENV[k] for k in ("PYTHONDONTWRITEBYTECODE", "OMP_NUM_THREADS",
                    "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")},
                  scope="Import-only anchors, plus the existing numerical native preparation invoked directly or through a minimal Python exec launcher. No Python reducer implementation or fitting.",
                  cache="warm OS caches", seed=20261004, repeats=REPEATS, bursts_per_case=BURSTS,
                  files=[str(f) for f in FILES],
                  corpus_note="Same 13-file, 11-ROACH corpus as the original preparation benchmark",
                  commands={case:command(case, REP) for case in cases},
                  source_sha256={str(p.resolve()):hashlib.sha256(p.read_bytes()).hexdigest() for p in sources},
                  summary=summary, singles=singles, bursts=bursts)
    output = HERE / "results/2026-10-04-startup-envelope.json"
    output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(json.dumps(summary, indent=2))
    print("Saved", output)


if __name__ == "__main__":
    main()
