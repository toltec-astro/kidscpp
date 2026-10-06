"""Measure thirteen independent installed-core fitting processes on real files.

Requires NumPy, Astropy and netCDF4. Uses POSIX wait4 for per-child CPU/RSS.
One validation/warmup invocation per input precedes the recorded bursts.
"""
from pathlib import Path
import argparse
import json
import os
import platform
import statistics
import subprocess
import sys
import tempfile
import time

import numpy as np
from astropy.table import Table
from netCDF4 import Dataset


def same_report(left, right):
    a, b = Table.read(left), Table.read(right)
    assert a.colnames == b.colnames
    for name in a.colnames:
        if name != "fit_seconds":
            np.testing.assert_array_equal(a[name], b[name], err_msg=name)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--profile", type=Path, required=True)
    parser.add_argument("--cli", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--threads", type=int, nargs="+", default=[1, 2])
    args = parser.parse_args()
    if args.repeats < 1 or any(n < 1 for n in args.threads):
        parser.error("repeats and threads must be positive")
    data = args.data_root.resolve() / "data_lmt/toltec/tcs"
    inputs = sorted(data.glob("toltec*/toltec*_110248_*tune.nc"))
    inputs += [data / "toltec0/toltec0_131289_000_0001_2025_03_19_12_24_21_tune.nc",
               data / "toltec11/toltec11_110247_000_0001_2023_06_03_10_28_21_targsweep.nc"]
    assert len(inputs) == len(set(inputs)) == 13 and all(p.is_file() for p in inputs)
    manifest = []
    for path in inputs:
        with Dataset(path) as file:
            manifest.append({"path": str(path), "bytes": path.stat().st_size,
                "roach": int(file["Header.Toltec.RoachIndex"][...]),
                "obsnum": int(file["Header.Toltec.ObsNum"][...]),
                "shape": list(file["Data.Toltec.Is"].shape)})
    report = {"platform": platform.platform(), "machine": platform.machine(),
              "cpu_count": os.cpu_count(), "inputs": manifest,
              "scope": "13 distinct files; 11 ROACH tunes from obs 110248, a ROACH-0 tune from obs 131289, and a ROACH-11 target sweep from obs 110247",
              "excluded": [{"file": "toltec11_130764_000_0001_2025_03_16_02_23_39_tune.nc",
                            "reason": "invalid Header.Toltec.NumSweepSteps"}],
              "repeats": args.repeats, "runs": {}, "summary": {}}
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1"}
    report["thread_environment"] = {k: env[k] for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")}
    profile = str(args.profile.resolve())
    with tempfile.TemporaryDirectory(prefix="kids-13-process-") as temporary:
        root = Path(temporary)
        for i, source in enumerate(inputs):
            left, right = root / f"warm-{i}.ecsv", root / f"cli-{i}.ecsv"
            subprocess.run([profile, str(source), str(left), str(root / f"warm-{i}.json"), "1"],
                           env=env, check=True, capture_output=True)
            subprocess.run([str(args.cli.resolve()), "--log-level", "off", "fit", str(source), "-o", str(right)],
                           env=env, check=True, capture_output=True)
            same_report(left, right)
        report["profile_matches_cli"] = len(inputs)
        for mode in ("cli", "profile"):
            report["runs"][mode] = {str(n): [] for n in args.threads}
            report["summary"][mode] = {}
            for repeat in range(args.repeats):
                # Alternate worker-budget order to reduce systematic run-order bias.
                for threads in (args.threads if repeat % 2 == 0 else args.threads[::-1]):
                    children = {}
                    burst_start = time.perf_counter()
                    for i, source in enumerate(inputs):
                        stem = f"{mode}-{threads}-{repeat}-{i}"
                        output, timings = root / f"{stem}.ecsv", root / f"{stem}.json"
                        command = ([profile, str(source), str(output), str(timings), str(threads)]
                            if mode == "profile" else [str(args.cli.resolve()), "--log-level", "off",
                                "fit", str(source), "-o", str(output), "--execution",
                                "seq" if threads == 1 else "thr", "--threads", str(threads)])
                        log = (root / f"{stem}.log").open("wb")
                        started = time.perf_counter()
                        child = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT, env=env)
                        children[child.pid] = (child, i, started, timings, log)
                    jobs, failures = [], []
                    while children:
                        pid, status, usage = os.wait4(-1, 0)
                        finished = time.perf_counter()
                        child, i, started, timings, log = children.pop(pid)
                        child.returncode = os.waitstatus_to_exitcode(status)
                        log.close()
                        if child.returncode:
                            failures.append(Path(log.name).read_text())
                            continue
                        job = json.loads(timings.read_text()) if mode == "profile" else {}
                        job.update({"input": i, "wall_seconds": finished - started,
                                    "user_seconds": usage.ru_utime, "system_seconds": usage.ru_stime,
                                    "peak_rss_bytes": usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)})
                        if mode == "profile":
                            job["outside_timed_stages_seconds"] = job["wall_seconds"] - job["seconds"]["total_in_main"]
                        jobs.append(job)
                    if failures:
                        raise RuntimeError("\n".join(failures))
                    wall = time.perf_counter() - burst_start
                    report["runs"][mode][str(threads)].append(
                        {"wall_seconds": wall, "jobs": sorted(jobs, key=lambda j: j["input"])})
                    # Validation is outside the timed burst, for all 13 outputs.
                    for i in range(len(inputs)):
                        same_report(root / f"{mode}-{threads}-{repeat}-{i}.ecsv", root / f"cli-{i}.ecsv")
            for threads in args.threads:
                runs = report["runs"][mode][str(threads)]
                jobs = [job for run in runs for job in run["jobs"]]
                summary = {
                    "burst_median_seconds": statistics.median(run["wall_seconds"] for run in runs),
                    "slowest_job_seconds": max(job["wall_seconds"] for job in jobs),
                    "median_job_seconds": statistics.median(job["wall_seconds"] for job in jobs),
                    "max_job_rss_bytes": max(job["peak_rss_bytes"] for job in jobs),
                    "sum_job_peak_rss_upper_bound_bytes": max(sum(job["peak_rss_bytes"] for job in run["jobs"]) for run in runs)}
                if mode == "profile":
                    summary["median_stage_seconds"] = {name: statistics.median(job["seconds"][name] for job in jobs)
                                                       for name in jobs[0]["seconds"]}
                    summary["median_outside_timed_stages_seconds"] = statistics.median(job["outside_timed_stages_seconds"] for job in jobs)
                report["summary"][mode][str(threads)] = summary
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report["summary"], indent=2))


if __name__ == "__main__":
    main()
