#!/usr/bin/env python3
"""Validate native preparation against SweepReducer, then time singles/bursts.

Default burst corpus: 11 ROACH tune files from observation 110248 plus two
real ROACH-0 files from 2025. It is a 13-job contention probe, not a complete
13-ROACH acquisition. An explicit JSON list of files can replace the corpus.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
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
CPP = HERE.parents[3]
REF = CPP.parent / "python/toltec_astro_dev/run/data_lmt/toltec/tcs/toltec0"
THREADS = {k: "1" for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")}
ENV = dict(os.environ, **THREADS, PYTHONDONTWRITEBYTECODE="1")


def default_corpus():
    files = [CPP / f"tolteca_test_data/data_lmt/toltec/tcs/toltec{r}/toltec{r}_110248_000_0001_2023_06_03_10_29_29_tune.nc"
             for r in (0,1,2,3,4,6,7,8,9,11,12)]
    return files + [REF / "toltec0_145609_000_0001_2025_10_31_09_26_59_tune.nc",
                    REF / "toltec0_145606_000_0001_2025_10_31_09_22_14_targsweep.nc"]


def command(backend, file, repeats=1, output=None, profile=False):
    cmd = ([str(HERE / "build/native")] if backend == "native" else
           [sys.executable, str(HERE / "python_worker.py")]) + [str(file), str(repeats)]
    if output: cmd.append(str(output))
    if backend == "tolteca-eager": cmd.append("--eager")
    if profile: cmd.append("--profile")
    return cmd


def launch(backend, file, repeats=1, output=None, profile=False, epoch=None):
    cmd = command(backend, file, repeats, output, profile)
    start = perf_counter()
    p = subprocess.run(cmd, env=ENV, capture_output=True, text=True, timeout=120)
    end = perf_counter()
    if p.returncode: raise RuntimeError(f"{backend}: {file}\n{p.stderr}")
    result = json.loads(p.stdout)
    result.update(file=str(file), process_wall_ms=(end-start)*1000,
                  launch_offset_ms=(start-epoch)*1000 if epoch is not None else 0,
                  finish_offset_ms=(end-epoch)*1000 if epoch is not None else (end-start)*1000)
    return result


def digest(p):
    with p.open("rb") as f: return hashlib.file_digest(f, "sha256").hexdigest()


def stats(values):
    qs = statistics.quantiles(values,n=4) if len(values)>1 else [values[0]]*3
    return {"n":len(values), "median":statistics.median(values),"min":min(values),"max":max(values),
            "q25":qs[0],"q75":qs[2]}


def validate(files):
    import numpy as np
    records = []
    with tempfile.TemporaryDirectory(dir=HERE / "build",prefix="validation-") as tmp:
        for file in files:
            paths = [Path(tmp)/"python.bin", Path(tmp)/"native.bin"]
            python = launch("tolteca",file,output=paths[0])
            native = launch("native",file,output=paths[1])
            assert python["shape"]==native["shape"]
            shape=python["shape"]; size=int(np.prod(shape)); groups=shape[0]*shape[2]
            wanted,actual = [np.fromfile(p,dtype=np.float64) for p in paths]
            assert actual.size==wanted.size==5*size+2*groups
            assert np.isfinite(actual).all() and np.isfinite(wanted).all()
            # Means/std in recorded I/Q units. Frequencies/counts/LO must match exactly.
            np.testing.assert_allclose(actual[:4*size],wanted[:4*size],rtol=1e-12,atol=1e-9)
            np.testing.assert_array_equal(actual[4*size:],wanted[4*size:])
            errors = {name:float(np.max(abs(actual[n*size:(n+1)*size]-wanted[n*size:(n+1)*size])))
                      for n,name in enumerate(("I","Q","unc_I","unc_Q","frequency"))}
            records.append({"file":str(file),"shape":shape,"samples":python["samples"],
                            "values_checked":actual.size,"max_absolute_errors":errors})
            print("Validated",file.name,shape,flush=True)
    return records


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest",type=Path,help="JSON list of 13 explicit input paths")
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--fresh-runs",type=int,default=7)
    parser.add_argument("--warm-sessions",type=int,default=3)
    parser.add_argument("--warm-repeats",type=int,default=6)
    parser.add_argument("--bursts",type=int,default=5)
    args=parser.parse_args()
    if min(args.fresh_runs,args.warm_sessions,args.bursts)<1 or args.warm_repeats<2:
        parser.error("need positive trials and >=2 warm repeats")
    files=[Path(p).resolve() for p in (json.loads(args.manifest.read_text()) if args.manifest else default_corpus())]
    if len(files)!=13 or any(not p.is_file() for p in files):
        parser.error("need 13 existing explicit fixture files")
    representative=files[-2]
    validation=validate(files)
    rng=random.Random(20261004)
    fresh,resident,bursts=[],[],[]
    for trial in range(args.fresh_runs):
        order=["tolteca","native"];rng.shuffle(order)
        for backend in order: fresh.append(launch(backend,representative))
        print(f"Fresh single round {trial+1}/{args.fresh_runs}",flush=True)
    for trial in range(args.warm_sessions):
        order=["tolteca","tolteca-eager","native"];rng.shuffle(order)
        for backend in order: resident.append(launch(backend,representative,args.warm_repeats))
        print(f"Resident round {trial+1}/{args.warm_sessions}",flush=True)
    for trial in range(args.bursts):
        order=["tolteca","native"];rng.shuffle(order)
        for backend in order:
            schedule=files.copy();rng.shuffle(schedule)
            # Threads only launch/reap separate processes. Every file is an independent job.
            with ThreadPoolExecutor(max_workers=13) as executor:
                epoch=perf_counter()
                futures=[executor.submit(launch,backend,file,epoch=epoch) for file in schedule]
                jobs=[f.result() for f in futures]
            record={"backend":backend,"trial":trial,"makespan_ms":max(j["finish_offset_ms"] for j in jobs),
                    "launch_spread_ms":max(j["launch_offset_ms"] for j in jobs)-min(j["launch_offset_ms"] for j in jobs),
                    "sum_child_peak_rss_native":sum(j["maxrss_native"] for j in jobs),"jobs":jobs}
            bursts.append(record)
            print(f"Burst {trial+1}/{args.bursts} {backend}: {record['makespan_ms']:.1f} ms",flush=True)
    # Timing hooks only in separate diagnostic processes, after primary measurements.
    profiles=[launch(backend,representative,3,profile=True) for backend in ("tolteca","tolteca-eager")]
    summary={}
    for backend in ("tolteca","tolteca-eager","native"):
        fs=[r for r in fresh if r["backend"]==backend]
        rs=[r for r in resident if r["backend"]==backend]
        bs=[r for r in bursts if r["backend"]==backend]
        row={}
        if fs:
            row["fresh_process_ms"]=stats([r["process_wall_ms"] for r in fs])
            row["fresh_phases_ms"]={k:stats([r["runs"][0][k] for r in fs]) for k in fs[0]["runs"][0]}
            if "import_ms" in fs[0]:row["import_ms"]=stats([r["import_ms"] for r in fs])
        if rs:
            row["resident_phases_ms"]={k:stats([call[k] for r in rs for call in r["runs"][1:]]) for k in rs[0]["runs"][0]}
        if bs:
            row["burst_makespan_ms"]=stats([b["makespan_ms"] for b in bs])
            row["burst_sum_child_peak_rss_native"]=stats([b["sum_child_peak_rss_native"] for b in bs])
        summary[backend]=row
    source_files=list(HERE.glob("*.py"))+list(HERE.glob("*.cpp"))
    # Hash active Python implementation too: the package is an editable checkout.
    import tolteca_datamodels.toltec.kids.sweep as sweep_module
    import tolteca_datamodels.toltec.kids.blocks as blocks_module
    import tolteca_datamodels.toltec.kids.core as core_module
    python_sources=[Path(m.__file__) for m in (sweep_module,blocks_module,core_module)]
    report={"created_utc":datetime.now(timezone.utc).isoformat(),
            "scope":"Sweep preparation only; no fitting/checker/finder/output publication or acquisition readiness",
            "corpus_note":"Explicit caller manifest" if args.manifest else
                "11 ROACHs from observation 110248; ROACHs 5 and 10 absent. Two additional ROACH-0 sweeps substitute for a 13-file contention probe.",
            "representative":str(representative),"thread_environment":THREADS,"cache":"warm OS file cache",
            "rss_note":"sum of individual process peak RSS; not simultaneous aggregate physical memory",
            "rss_unit":"bytes" if sys.platform=="darwin" else "KiB",
            "host":{"platform":platform.platform(),"logical_cpus":os.cpu_count()},
            "config":{"fresh_runs":args.fresh_runs,"warm_sessions":args.warm_sessions,
                      "warm_repeats":args.warm_repeats,"bursts":args.bursts,"schedule_seed":20261004},
            "build":json.loads((HERE/"build/build.json").read_text()),
            "files":[{"path":str(p),"bytes":p.stat().st_size,"sha256":digest(p)} for p in files],
            "source_sha256":{str(p):digest(p) for p in source_files+python_sources},
            "validation":validation,"summary":summary,"fresh":fresh,"resident":resident,"bursts":bursts,
            "diagnostic_profiles":profiles}
    args.output.parent.mkdir(parents=True,exist_ok=True)
    args.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps(summary,indent=2))
    print("Saved",args.output)


if __name__=="__main__":main()
