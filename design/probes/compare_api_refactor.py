"""Compare API-refactor CLI numerics and alternating process timings.

Supply a binary built at the preceding revision and one built from the current
checkout, using the same Release toolchain/dependencies. Inputs are read-only;
all products go into a temporary directory. Timings include startup and output.
"""
from pathlib import Path
import argparse
import json
import statistics
import subprocess
import tempfile
import time

import numpy as np
from astropy.table import Table
from netCDF4 import Dataset


def arrays(path):
    if path.suffix == ".ecsv":
        table = Table.read(path)
        return {name: np.asarray(table[name]) for name in table.colnames if name != "fit_seconds"}
    result = {}
    with Dataset(path) as root:
        def read(group, prefix=""):
            for name, variable in group.variables.items():
                result[prefix + name] = np.asarray(variable[:])
            for name, child in group.groups.items():
                read(child, prefix + name + "/")
        read(root)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--before", type=Path, required=True)
    parser.add_argument("--after", type=Path, required=True)
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--repeat", type=int, default=7)
    args = parser.parse_args()
    data = args.data_root / "data_lmt/toltec/tcs/toltec0"
    tune = data / "toltec0_131289_000_0001_2025_03_19_12_24_21_tune.nc"
    stream = data / "toltec0_131289_000_0002_2025_03_19_12_25_40.nc"
    with Dataset(stream) as file:
        count = min(4096, file["Data.Toltec.Is"].shape[0])
    cases = {"sweep": (tune, [], ".nc"), "fit": (tune, [], ".ecsv"),
             "solve": (stream, ["--samples", "0", str(count), "--calibration-accumlen", "524288"], ".nc")}
    report = {"before": str(args.before.resolve()), "after": str(args.after.resolve()),
              "repeat": args.repeat, "solve_samples": count, "cases": {}}
    with tempfile.TemporaryDirectory(prefix="kids-api-comparison-") as temporary:
        for operation, (source, extra, suffix) in cases.items():
            elapsed = {"before": [], "after": []}
            products = {}
            for run in range(args.repeat + 1):
                for label in (["before", "after"] if run % 2 else ["after", "before"]):
                    dest = Path(temporary) / f"{operation}-{label}-{run}{suffix}"
                    start = time.perf_counter()
                    subprocess.run([str(getattr(args, label).resolve()), "--log-level", "off", operation,
                                    str(source), "-o", str(dest), *extra], check=True, capture_output=True)
                    duration = time.perf_counter() - start
                    if run: elapsed[label].append(duration)
                    products[label] = dest
            a, b = (arrays(products[label]) for label in ("before", "after"))
            assert a.keys() == b.keys(), (operation, a.keys(), b.keys())
            for name in a:
                np.testing.assert_array_equal(a[name], b[name], err_msg=f"{operation}/{name}")
            report["cases"][operation] = {"identical_arrays": len(a), "elapsed_seconds": elapsed,
                "median_seconds": {key: statistics.median(value) for key, value in elapsed.items()}}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({k: {"identical_arrays": v["identical_arrays"], **v["median_seconds"]}
                      for k, v in report["cases"].items()}, indent=2))


if __name__ == "__main__":
    main()
