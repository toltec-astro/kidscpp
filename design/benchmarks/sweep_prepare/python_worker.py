#!/usr/bin/env python3
"""Measure the real Tolteca SweepReducer, without implementing a substitute."""
from time import perf_counter
ENTRY = perf_counter()
import argparse
from collections import defaultdict
import json
from pathlib import Path
import resource
import sys

IMPORT_BEGIN = perf_counter()
import numpy as np
import xarray as xr
import netCDF4
from tolteca_datamodels.toltec import open_toltec
from tolteca_datamodels.toltec.kids import SweepReducer, ReducedSweepView
IMPORT_MS = (perf_counter() - IMPORT_BEGIN) * 1000
FIELDS = ("I", "Q", "unc_I", "unc_Q", "frequency")


class Profile:
    """Optional diagnostic attribution; not used for primary latency timings."""
    def __init__(self):
        self.times = defaultdict(float)
        self.calls = defaultdict(int)
        self.originals = []
        self.active = False

    def install(self):
        from xarray.backends.netCDF4_ import NetCDF4ArrayWrapper
        def wrap(obj, name, key):
            original = getattr(obj, name)
            self.originals.append((obj, name, original))
            def measured(*args, **kwargs):
                if not self.active:
                    return original(*args, **kwargs)
                label = key(args) if callable(key) else key
                start = perf_counter()
                try:
                    return original(*args, **kwargs)
                finally:
                    self.times[label] += (perf_counter()-start)*1000
                    self.calls[label] += 1
            setattr(obj, name, measured)
        for name in ("mean", "std", "unique"):
            wrap(np, name, name)
        wrap(NetCDF4ArrayWrapper, "__getitem__", lambda a: "read:" + a[0].variable_name)

    def restore(self):
        for obj, name, original in reversed(self.originals):
            setattr(obj, name, original)


def extract(result):
    view = ReducedSweepView(result)
    arrays = []
    for name in FIELDS:
        a = np.asarray(getattr(view, name).data)
        arrays.append(a if a.ndim == 3 else a[None, ...])
    return view, arrays


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("file", type=Path)
    parser.add_argument("repeats", type=int)
    parser.add_argument("output", type=Path, nargs="?")
    parser.add_argument("--eager", action="store_true", help="separately time I/Q/LO materialization")
    parser.add_argument("--profile", action="store_true")
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("repeats must be positive")
    profile = Profile()
    if args.profile:
        profile.install()
    reducer = SweepReducer()
    records, witness = [], 0.
    for repeat in range(args.repeats):
        start = perf_counter()
        with open_toltec(args.file, engine="netcdf4") as ds:
            opened = perf_counter()
            if args.eager:
                for name in ("Data.Toltec.Is", "Data.Toltec.Qs", "Data.Toltec.LoFreq"):
                    ds[name].load()
            loaded = perf_counter()
            profile.active = args.profile
            result = reducer(ds, force=True)
            profile.active = False
            reduced = perf_counter()
            view, arrays = extract(result)
            ready = perf_counter()
            if repeat == 0:
                first_ready_ms = (ready-ENTRY)*1000
            records.append({"open_ms": (opened-start)*1000, "materialize_ms": (loaded-opened)*1000,
                            "reduce_ms": (reduced-loaded)*1000, "handoff_ms": (ready-reduced)*1000,
                            "total_ms": (ready-start)*1000})
            witness += float(arrays[0].flat[repeat % arrays[0].size])
            samples = int(ds["Data.Toltec.Is"].shape[0])
            shape = arrays[0].shape
            if args.output and repeat == args.repeats-1:
                # Validate counts/LO independently of the reducer's output attrs,
                # which retain only one block's sample counts after concat.
                lo = np.asarray(ds["Data.Toltec.LoFreq"].values)
                edges = np.r_[0, np.flatnonzero(np.diff(lo)<0)+1, lo.size]
                grouped = [np.unique(lo[a:b], return_counts=True) for a,b in zip(edges[:-1],edges[1:])]
                counts = np.concatenate([c for _,c in grouped]).astype(np.float64)
                reduced_lo = np.asarray(view.f_lo.data, dtype=np.float64)
                if reduced_lo.size == shape[2]:
                    reduced_lo = np.broadcast_to(reduced_lo, (shape[0],shape[2]))
                with args.output.open("wb") as stream:
                    for a in arrays: np.asarray(a, dtype=np.float64).tofile(stream)
                    counts.tofile(stream);reduced_lo.tofile(stream)
            del result, view, arrays
    if args.profile:
        profile.restore()
    print(json.dumps({"backend": "tolteca-eager" if args.eager else "tolteca",
                      "shape": shape, "samples": samples, "import_ms": IMPORT_MS,
                      "first_ready_ms": first_ready_ms,
                      "witness": witness, "runs": records,
                      "maxrss_native": resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                      "profile_ms": dict(profile.times), "profile_calls": dict(profile.calls),
                      "versions": {"python": sys.version.split()[0], "numpy": np.__version__,
                                   "xarray": xr.__version__, "netCDF4": netCDF4.__version__}},
                     allow_nan=False))


if __name__ == "__main__":
    main()
