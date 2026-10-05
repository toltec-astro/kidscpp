#!/usr/bin/env python3
"""Time fresh interpreter/import-only processes; profile imports separately."""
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
from time import perf_counter

HERE = Path(__file__).resolve().parent
ENV = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", **{
    k: "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                      "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")})
SCIENTIFIC = [("numpy", "import numpy as np"), ("xarray", "import xarray as xr"),
              ("netCDF4", "import netCDF4")]
PUBLIC = SCIENTIFIC + [
    ("toltec", "from tolteca_datamodels.toltec import open_toltec"),
    ("sweep_exports", "from tolteca_datamodels.toltec.kids import SweepReducer, ReducedSweepView")]
DIRECT = SCIENTIFIC + [
    ("sweep_module", "from tolteca_datamodels.toltec.kids.sweep import SweepReducer, ReducedSweepView")]


def child_code(stages):
    # Match the standard-library setup preceding the original worker's import timer.
    code = """from time import perf_counter
import argparse
from collections import defaultdict
import json
from pathlib import Path
import resource
import sys
phases = {}
"""
    for name, statement in stages:
        code += f"start = perf_counter()\n{statement}\nphases[{name!r}] = (perf_counter()-start)*1000\n"
    code += """print(json.dumps({"phases_ms": phases, "import_ms": sum(phases.values()),
    "module_count": len(sys.modules),
    "versions": {name: getattr(sys.modules[name], "__version__", None)
                 for name in ("numpy", "xarray", "netCDF4") if name in sys.modules}}))
"""
    return code


def stats(values):
    return {"n": len(values), "median": statistics.median(values),
            "min": min(values), "max": max(values)}


def parse_trace(trace):
    nodes = []
    for line in trace.splitlines():
        if not line.startswith("import time:"):
            continue
        fields = line.removeprefix("import time:").split("|", 2)
        if len(fields) != 3:
            continue
        try:
            self_us, cumulative_us = int(fields[0]), int(fields[1])
        except ValueError:
            continue
        name = fields[2]
        nodes.append({"module": name.strip(), "self_ms": self_us / 1000,
                      "cumulative_ms": cumulative_us / 1000,
                      "depth": (len(name) - len(name.lstrip()) - 1) // 2})
    return nodes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--repeats", type=int, default=9)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    cases = {"python_no_site": ["-S", "-c", "pass"], "python": ["-c", "pass"],
             "scientific_stack": ["-c", child_code(SCIENTIFIC)],
             "sweep_public": ["-c", child_code(PUBLIC)],
             "sweep_direct_module": ["-c", child_code(DIRECT)]}
    records = []
    rng = random.Random(20261004)
    for trial in range(args.repeats):
        order = list(cases)
        rng.shuffle(order)
        for name in order:
            start = perf_counter()
            result = subprocess.run([sys.executable, *cases[name]], env=ENV,
                                    capture_output=True, text=True, timeout=60, check=True)
            wall_ms = (perf_counter() - start) * 1000
            detail = json.loads(result.stdout) if result.stdout else {}
            records.append(dict(case=name, trial=trial, process_wall_ms=wall_ms, **detail))
        print(f"Import round {trial+1}/{args.repeats}", flush=True)
    summary = {}
    for name in cases:
        rows = [r for r in records if r["case"] == name]
        summary[name] = {"process_wall_ms": stats([r["process_wall_ms"] for r in rows])}
        if "phases_ms" in rows[0]:
            summary[name].update(import_ms=stats([r["import_ms"] for r in rows]),
                                 module_count=stats([r["module_count"] for r in rows]),
                                 phases_ms={k: stats([r["phases_ms"][k] for r in rows])
                                            for k in rows[0]["phases_ms"]})
    # Never mix importtime instrumentation into the primary latency samples.
    traced = subprocess.run([sys.executable, "-X", "importtime", *cases["sweep_public"]],
                            env=ENV, capture_output=True, text=True, timeout=60, check=True)
    nodes = parse_trace(traced.stderr)
    assert nodes and any(n["module"] == "tolteca_datamodels.toltec" for n in nodes)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    trace_path = args.output.with_suffix(".importtime.txt")
    trace_path.write_text(traced.stderr)
    project_nodes = [n for n in nodes if n["module"].split(".")[0] in
                     ("tolteca_datamodels", "tolteca_kidsproc", "tollan")]
    report = {"created_utc": datetime.now(timezone.utc).isoformat(),
              "python": sys.version, "executable": sys.executable,
              "platform": platform.platform(), "logical_cpus": os.cpu_count(),
              "protocol": "Sequential shuffled fresh processes; warm OS caches; no file reading or reduction; no CPU pinning",
              "bytecode": "PYTHONDONTWRITEBYTECODE=1; existing bytecode caches may be read",
              "environment": {k: ENV[k] for k in ENV if k in (
                  "PYTHONDONTWRITEBYTECODE", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
                  "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")},
              "seed": 20261004, "cases": cases, "records": records, "summary": summary,
              "trace": {"path": str(trace_path), "child_report": json.loads(traced.stdout),
                        "project_self_ms": sum(n["self_ms"] for n in project_nodes),
                        "nodes": nodes},
              "source_sha256": {str(Path(__file__).resolve()):
                                 hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}}
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
    print(json.dumps(summary, indent=2))
    print("Saved", args.output)


if __name__ == "__main__":
    main()
