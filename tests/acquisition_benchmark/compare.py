"""Compare legacy/native acquisition fitting, serially and in 13-process bursts.

Uses real, distinct files and fresh outputs. Validation and warmup precede
timing. The production CLI measures total cost; the installed API consumer
attributes native stages. No fitting implementation is duplicated here.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import platform
import random
import statistics
import subprocess
import sys
import tempfile
import time

import numpy as np
from astropy.table import Table
from netCDF4 import Dataset

from run import same_report
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from compare_fitting import prediction


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def measure_batch(commands, folder, concurrency, env):
    """Bounded launches and wait4 usage; JSON parsing stays outside timing."""
    children, measurements = {}, []
    start = time.perf_counter()
    cursor = 0
    try:
        while cursor < len(commands) or children:
            while cursor < len(commands) and len(children) < concurrency:
                log = (folder / f"{cursor}.log").open("wb")
                began = time.perf_counter()
                child = subprocess.Popen(commands[cursor], stdout=log,
                                         stderr=subprocess.STDOUT, env=env)
                children[child.pid] = (child, cursor, began, log)
                cursor += 1
            pid, status, usage = os.wait4(-1, os.WNOHANG)
            if pid == 0:
                if any(time.perf_counter() - c[2] > 180 for c in children.values()):
                    raise TimeoutError("acquisition process exceeded 180 seconds")
                time.sleep(.001)
                continue
            finished = time.perf_counter()
            child, index, began, log = children.pop(pid)
            child.returncode = os.waitstatus_to_exitcode(status)
            log.close()
            if child.returncode:
                raise RuntimeError(Path(log.name).read_text())
            measurements.append({"input": index, "wall_seconds": finished - began,
                "launch_offset_seconds": began - start, "exit_offset_seconds": finished - start,
                "user_seconds": usage.ru_utime, "system_seconds": usage.ru_stime,
                "peak_rss_bytes": usage.ru_maxrss * (1 if sys.platform == "darwin" else 1024)})
        return {"wall_seconds": time.perf_counter() - start,
                "processes": sorted(measurements, key=lambda r: r["input"])}
    finally:
        for child, _, _, log in children.values():
            child.kill()
            child.wait()
            log.close()


def summary(runs):
    processes = [p for run in runs for p in run["processes"]]
    result = {
        "batch_median_seconds": statistics.median(r["wall_seconds"] for r in runs),
        "batch_range_seconds": [min(r["wall_seconds"] for r in runs), max(r["wall_seconds"] for r in runs)],
        "process_median_seconds": statistics.median(p["wall_seconds"] for p in processes),
        "slowest_process_seconds": max(p["wall_seconds"] for p in processes),
        "max_process_peak_rss_bytes": max(p["peak_rss_bytes"] for p in processes),
        "sum_process_peak_rss_upper_bound_bytes": max(sum(p["peak_rss_bytes"] for p in r["processes"]) for r in runs),
        "per_input_median_seconds": [statistics.median(p["wall_seconds"] for p in processes if p["input"] == i)
                                     for i in range(len(runs[0]["processes"]))]}
    if "seconds" in processes[0]:
        result["median_stage_seconds"] = {
            key: statistics.median(p["seconds"][key] for p in processes)
            for key in processes[0]["seconds"]}
        result["median_outside_stages_seconds"] = statistics.median(
            p["wall_seconds"] - p["seconds"]["total_in_main"] for p in processes)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data_root", type=Path, required=True)
    parser.add_argument("--native", type=Path, required=True)
    parser.add_argument("--legacy", type=Path, required=True)
    parser.add_argument("--profile", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("repeats must be positive")
    data = args.data_root.resolve() / "data_lmt/toltec/tcs"
    inputs = sorted(data.glob("toltec*/toltec*_110248_*tune.nc"))
    inputs += [data / "toltec0/toltec0_131289_000_0001_2025_03_19_12_24_21_tune.nc",
               data / "toltec11/toltec11_110247_000_0001_2023_06_03_10_28_21_targsweep.nc"]
    assert len(inputs) == len(set(inputs)) == 13 and all(p.is_file() for p in inputs)
    executables = {name: getattr(args, name).resolve() for name in ("native", "legacy", "profile")}
    manifest = []
    for path in inputs:
        with Dataset(path) as file:
            manifest.append({"path": str(path), "sha256": sha(path), "bytes": path.stat().st_size,
                "roach": int(file["Header.Toltec.RoachIndex"][...]),
                "shape": list(file["Data.Toltec.Is"].shape)})
    repo = Path(__file__).resolve().parents[2]
    report = {"source_revision": subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=repo, text=True).strip(),
        "runner_sha256": sha(Path(__file__)), "platform": platform.platform(), "cpu_count": os.cpu_count(),
        "executables": {k: {"path": str(v), "sha256": sha(v)} for k, v in executables.items()},
        "inputs": manifest, "repeats": args.repeats, "validation": [], "runs": {}, "summary": {},
        "scope": "Warm-cache 13 distinct files, not a complete 13-ROACH observation. Missing ROACHs 5/10; extra ROACH-0 tune and ROACH-11 target sweep."}
    for key in ("native", "legacy"):
        report["executables"][key]["version"] = subprocess.check_output(
            [executables[key], "--version"], text=True, stderr=subprocess.DEVNULL).strip()
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "VECLIB_MAXIMUM_THREADS": "1"}
    report["thread_environment"] = {k: env[k] for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")}
    configurations = [(mode, workers, concurrent) for concurrent in (1, 13)
                      for mode, workers in (("legacy", 1), ("native", 1), ("native", 2), ("profile", 1), ("profile", 2))]
    rng = random.Random(20261006)
    with tempfile.TemporaryDirectory(prefix="kids-acquisition-compare-") as temporary:
        root = Path(temporary)
        def command(mode, workers, i, folder):
            output = folder / f"{i}.ecsv"
            if mode == "legacy":
                return [str(executables[mode]), str(inputs[i]), "--grppiex", "seq", "-l", "off", "-o", str(output)]
            if mode == "profile":
                return [str(executables[mode]), str(inputs[i]), str(output), str(folder / f"{i}.json"), str(workers)]
            return [str(executables[mode]), "--log_level", "off", "fit", str(inputs[i]), "-o", str(output),
                    "--execution", "seq" if workers == 1 else "thr", "--threads", str(workers)]

        # Independent product checks precede timing. Native raw reduction output
        # supplies actual received f/I/Q for the existing residual comparator.
        for mode in executables:
            folder = root / f"warm-{mode}"
            folder.mkdir()
            for i in range(len(inputs)):
                cmd = command(mode, 1, i, folder)
                if mode == "native":
                    cmd += ["--processed_output", str(folder / f"{i}.nc")]
                subprocess.run(cmd, env=env, check=True, capture_output=True, timeout=180)
        for i in range(len(inputs)):
            same_report(root / f"warm-native/{i}.ecsv", root / f"warm-profile/{i}.ecsv")
            old, new = (Table.read(root / f"warm-{mode}/{i}.ecsv") for mode in ("legacy", "native"))
            assert len(old) == len(new) == manifest[i]["shape"][1]
            np.testing.assert_array_equal(new["chan"], np.arange(len(new)))
            np.testing.assert_array_equal(old["f_in"], new["f_in"])
            np.testing.assert_array_equal(old["flag"], new["flag"])
            delta = float(np.max(np.abs(old["f_out"] - new["f_out"])))
            assert delta < 1, (inputs[i], delta)
            with Dataset(root / f"warm-native/{i}.nc") as file:
                f = np.asarray(file["frequency_hz"][:])
                y = np.asarray(file["i"][:]) + 1j * np.asarray(file["q"][:])
            weight = 1 / (1 + (2 * (f - np.asarray(new["f_in"])) * 20000 / np.asarray(new["f_in"])) ** 2)
            ratio = np.sqrt(np.mean(np.abs(prediction(new, f) - y) ** 2 * weight, axis=0) /
                            np.mean(np.abs(prediction(old, f) - y) ** 2 * weight, axis=0))
            report["validation"].append({"input": i, "channels": len(new), "flags_and_tone_order_match": True,
                "max_handoff_difference_hz": delta, "input_window_rms_ratio_median": float(np.median(ratio)),
                "input_window_rms_ratio_max": float(np.max(ratio)), "profile_matches_cli": True})
        print("Validated legacy/native handoff and native stage consumer on all 13 inputs.", flush=True)
        for repeat in range(args.repeats):
            order = configurations.copy()
            rng.shuffle(order)
            for mode, workers, concurrency in order:
                name = f"{mode}-workers{workers}-processes{concurrency}"
                folder = root / f"{repeat}-{name}"
                folder.mkdir()
                commands = [command(mode, workers, i, folder) for i in range(len(inputs))]
                measured = measure_batch(commands, folder, concurrency, env)
                if mode == "profile":
                    for p in measured["processes"]:
                        p.update(json.loads((folder / f"{p['input']}.json").read_text()))
                reference = "legacy" if mode == "legacy" else "native"
                for i in range(len(inputs)):
                    same_report(folder / f"{i}.ecsv", root / f"warm-{reference}/{i}.ecsv")
                report["runs"].setdefault(name, []).append(measured)
                print(f"{repeat + 1}/{args.repeats} {name}: {measured['wall_seconds']:.3f} s", flush=True)
        report["summary"] = {key: summary(runs) for key, runs in report["runs"].items()}
        report["inputs_unchanged"] = all(sha(p) == m["sha256"] for p, m in zip(inputs, manifest))
        assert report["inputs_unchanged"]
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps(report["summary"], indent=2), flush=True)


if __name__ == "__main__":
    main()
