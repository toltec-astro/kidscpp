"""Compare real reference files through the actual legacy and v3 executables.

This is an optional integration check, not a performance benchmark. Requires
NumPy, Astropy and netCDF4. It never changes the legacy checkout or raw inputs.
Every invocation, exit status and log is retained below --output. Use a new
output directory for each run. Legacy fitting runs only to obtain its processed
sweep and a calibration for the solve comparison; v3 fitting is not tested.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import time

from astropy.table import Table
import netCDF4
import numpy as np


def fingerprint(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def values(dataset, name):
    dataset.set_auto_mask(False)
    return np.asarray(dataset[name][:])


def compare(old, new, *, rtol=1e-12, atol=1e-15):
    if old.shape != new.shape:
        return {"match": False, "old_shape": list(old.shape), "new_shape": list(new.shape)}
    finite = np.isfinite(old) & np.isfinite(new)
    pattern = (np.array_equal(np.isnan(old), np.isnan(new))
               and np.array_equal(np.isposinf(old), np.isposinf(new))
               and np.array_equal(np.isneginf(old), np.isneginf(new)))
    error = np.abs(old[finite] - new[finite])
    close = np.isclose(old[finite], new[finite], rtol=rtol, atol=atol)
    return {"match": bool(pattern and np.all(close)), "shape": list(old.shape),
            "values": old.size, "finite_values": int(finite.sum()),
            "nonfinite_patterns_match": pattern,
            "exact": bool(np.array_equal(old, new, equal_nan=True)),
            "max_abs_error": float(error.max(initial=0)),
            "outside_tolerance": int(np.count_nonzero(~close)), "rtol": rtol, "atol": atol}


def snapshot(source, samples, directory):
    """Copy a real acquisition prefix without modifying the original file."""
    directory.mkdir()
    target = directory / source.name
    with netCDF4.Dataset(source) as old, netCDF4.Dataset(target, "w", format="NETCDF4") as new:
        old.set_auto_maskandscale(False)
        sample_dim = old["Data.Toltec.Is"].dimensions[0]
        new.setncatts(old.__dict__)
        for name, dim in old.dimensions.items():
            new.createDimension(name, samples if name == sample_dim else len(dim))
        for name, var in old.variables.items():
            kwargs = {"fill_value": var.getncattr("_FillValue")} if "_FillValue" in var.ncattrs() else {}
            output = new.createVariable(name, var.datatype, var.dimensions, **kwargs)
            output.setncatts({k: var.getncattr(k) for k in var.ncattrs() if k != "_FillValue"})
            output.set_auto_maskandscale(False)
            selection = tuple(slice(0, samples) if d == sample_dim else slice(None) for d in var.dimensions)
            output[...] = var[selection] if selection else var[...]
    return target


def validate_report(report):
    """Require complete, finite comparisons and recognize only known failures."""
    failures = []
    differences = []

    def require(condition, message):
        if not condition:
            failures.append(message)

    def numerical(case, keys, name):
        require(case.get("legacy_returncode") == case.get("native_returncode") == 0,
                f"{name}: both executables must succeed")
        comparisons = case.get("comparisons", {})
        require(set(comparisons) == set(keys), f"{name}: missing or unexpected comparison arrays")
        for key, result in comparisons.items():
            require(result.get("match", False), f"{name}/{key}: numerical mismatch")
            require(result.get("values", 0) > 0 and
                    result.get("finite_values") == result.get("values"),
                    f"{name}/{key}: expected nonempty, entirely finite results")

    sweeps = report.get("sweeps", [])
    expected = report.get("expected_sweep_inputs", [])
    actual = [case["input"] for case in sweeps]
    require(bool(expected) and sorted(actual) == sorted(expected),
            "sweeps: incomplete or unexpected input coverage")
    for case in sweeps:
        name = Path(case["input"]).name
        numerical(case, ("i", "q", "frequency_hz"), name)
        require(case.get("fixed_repetitions_match_probe_counts", False),
                f"{name}: legacy repetitions differ from detected dwell counts")
        require(case.get("only_last_complete_block_reduced", False),
                f"{name}: acquisition default did not select a single completed block")

    streams = report.get("timestreams", [])
    cases = {case["case"]: case for case in streams}
    numeric_cases = {"header-2020-comparable", "external-fit-all", "external-fit-selected", "external-fit-slice-chunk"}
    behavior_cases = {"header-2020-original", "header-2024", "header-2025"}
    require(len(cases) == len(streams) and set(cases) == numeric_cases | behavior_cases,
            "timestreams: incomplete, duplicate or unexpected cases")
    commands = {command["name"]: command for command in report.get("commands", [])}
    for name in ("legacy-version", "native-version"):
        require(commands.get(name, {}).get("returncode") == 0, f"{name}: version query failed")
    for name in numeric_cases:
        case = cases.get(name, {})
        numerical(case, ("x", "r", "time", "f_in"), name)
        require(case.get("native_flagged_values") == 0, f"{name}: unexpected native flags")
        require(case.get("channel_identity_preserved", False), f"{name}: channel count/order changed")
        if name.startswith("external-fit"):
            require(case.get("fit_flags_preserved", False), f"{name}: source fit flags changed")
    for name in sorted(behavior_cases):
        case = cases.get(name, {})
        old_code, new_code = case.get("legacy_returncode"), case.get("native_returncode")
        old_log = commands.get(name + "-old", {}).get("log_tail", "")
        new_log = commands.get(name + "-new", {}).get("log_tail", "")
        if name == "header-2020-original":
            matches = (isinstance(old_code, int) and old_code != 0 and new_code == 0
                       and 'invalid key: "atten_sense"' in old_log)
            reason = "legacy writer fails on missing attenuation metadata; v3 succeeds"
        else:
            finite = case.get("legacy_finite_values", {})
            counts = [finite.get(key) for key in ("Data.Kids.xs", "Data.Kids.rs")]
            totals = case.get("legacy_total_values", {})
            nans = case.get("legacy_nan_values", {})
            correct_counts = counts == [0, 0] and all(
                totals.get(key, 0) > 0 and nans.get(key) == totals[key]
                for key in ("Data.Kids.xs", "Data.Kids.rs"))
            matches = (old_code == new_code == 0 and correct_counts
                       and case.get("native_all_invalid_calibration", False)
                       and case.get("channel_identity_preserved", False))
            reason = "both retain all channels with NaN x/r; v3 explicitly flags unusable calibration"
        require(matches, f"{name}: outcome differs from the documented behavior")
        if matches:
            differences.append({"case": name, "reason": reason})
    require(report.get("metadata_only_copy", {}).get("all_original_variable_values_unchanged") is True,
            "metadata-only copy: original values were not verified")
    arrays = [result for case in sweeps + streams for result in case.get("comparisons", {}).values()]
    return {"comparison_arrays": len(arrays),
            "numerical_mismatches": sum(not result["match"] for result in arrays),
            "sweep_cases": len(sweeps), "timestream_cases": len(streams),
            "sweep_values": sum(c.get("values", 0) for case in sweeps for c in case.get("comparisons", {}).values()),
            "timestream_xr_values": sum(case.get("comparisons", {}).get(key, {}).get("values", 0)
                                        for case in streams for key in ("x", "r")),
            "expected_behavior_differences": differences,
            "unexpected_failures": failures, "passed": not failures}


class Comparison:
    def __init__(self, args):
        self.args = args
        self.root = args.output.resolve()
        self.root.mkdir(parents=True, exist_ok=False)
        self.empty_reports = self.root / "empty-fit-reports"
        self.empty_reports.mkdir()
        self.report = {"legacy_executable": str(args.legacy),
                       "legacy_sha256": fingerprint(args.legacy),
                       "native_executable": str(args.native),
                       "native_sha256": fingerprint(args.native),
                       "sweeps": [], "timestreams": [], "commands": []}
        self.report["legacy_version"] = self.run("legacy-version", [args.legacy, "--version"])["log_tail"]
        self.report["native_version"] = self.run("native-version", [args.native, "--version"])["log_tail"]

    def save(self):
        (self.root / "report.json").write_text(json.dumps(self.report, indent=2) + "\n")

    def run(self, name, command):
        command = list(map(str, command))
        log = self.root / f"{name}.log"
        start = time.monotonic()
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
        with log.open("w") as stream:
            try:
                proc = subprocess.run(command, cwd=self.root, stdout=stream,
                                      stderr=subprocess.STDOUT, env=env, timeout=60)
                code = proc.returncode
            except subprocess.TimeoutExpired:
                code = "timeout"
        result = {"name": name, "command": command, "returncode": code,
                  "wall_seconds": time.monotonic() - start, "log": str(log),
                  "log_tail": log.read_text(errors="replace")[-1800:]}
        self.report["commands"].append(result)
        self.save()
        return result

    def legacy_solve(self, name, source, calibration=None, extra=()):
        dest = self.root / f"{name}-old.nc"
        cal = (["--solver_fitreportfile", calibration] if calibration else
               ["--solver_fitreportdir", self.empty_reports])
        result = self.run(name + "-old", [self.args.legacy, source, "--grppiex", "seq",
                                         "-l", "info", *cal, *extra, "-o", dest])
        return dest, result

    def native_solve(self, name, source, calibration=None, extra=()):
        dest = self.root / f"{name}-new.nc"
        cal = (["--calibration", calibration, "--calibration-order", "input"] if calibration else
               ["--calibration-accumlen", "524288"])
        result = self.run(name + "-new", [self.args.native, "solve", source, "-o", dest,
                                         *cal, *extra])
        return dest, result

    def time_case(self, name, source, calibration=None, channels=None,
                  old_extra=(), new_extra=(), note=None):
        old, old_result = self.legacy_solve(name, source, calibration, old_extra)
        if channels is not None:
            new_extra = [*new_extra, "--channels", ",".join(map(str, channels))]
        new, new_result = self.native_solve(name, source, calibration, new_extra)
        case = {"case": name, "input": str(source), "input_sha256": fingerprint(source),
                "legacy_returncode": old_result["returncode"],
                "native_returncode": new_result["returncode"], "note": note}
        if channels is not None:
            case["selected_channels"] = list(map(int, channels))
        if old_result["returncode"] == 0:
            with netCDF4.Dataset(old) as output:
                for stat in ("finite", "nan", "total"):
                    case[f"legacy_{stat}_values"] = {}
                for key in ("Data.Kids.xs", "Data.Kids.rs"):
                    data = values(output, key)
                    case["legacy_finite_values"][key] = int(np.isfinite(data).sum())
                    case["legacy_nan_values"][key] = int(np.isnan(data).sum())
                    case["legacy_total_values"][key] = data.size
        if new_result["returncode"] == 0:
            with netCDF4.Dataset(new) as b, netCDF4.Dataset(source) as raw:
                expected_channels = np.arange(raw['Data.Toltec.Is'].shape[1]) if channels is None else channels
                case["channel_identity_preserved"] = bool(np.array_equal(values(b, "chan"), expected_channels))
                flags = values(b, "flags")
                case["native_flagged_values"] = int(np.count_nonzero(flags))
                case["native_all_invalid_calibration"] = bool(
                    flags.size and np.all(flags & 8) and
                    np.isnan(values(b, "x")).all() and np.isnan(values(b, "r")).all())
                quality = values(b, "calibration_flags")
                case["native_nonphysical_channels"] = int(np.count_nonzero(quality & 1))
                case["native_unusable_channels"] = int(np.count_nonzero(quality & 2))
                case["normalization"] = float(b.iq_normalization)
                if calibration is not None:
                    source_flags = Table.read(calibration, format="ascii.ecsv")["flag"]
                    case["fit_flags_preserved"] = bool(np.array_equal(values(b, "fit_flag"), source_flags[expected_channels]))
        if old_result["returncode"] == new_result["returncode"] == 0 and not case.get("native_all_invalid_calibration", False):
            with netCDF4.Dataset(old) as a, netCDF4.Dataset(new) as b:
                case["comparisons"] = {}
                for old_key, new_key in (("Data.Kids.xs", "x"), ("Data.Kids.rs", "r")):
                    original = values(a, old_key)
                    if channels is not None:
                        original = original[:, channels]
                    case["comparisons"][new_key] = compare(original, values(b, new_key))
                case["comparisons"]["time"] = compare(values(a, "Data.Toltec.Ts"), values(b, "time_values"), rtol=0, atol=0)
                frequency = values(a, "Header.Kids.tones")
                if channels is not None:
                    frequency = frequency[channels]
                case["comparisons"]["f_in"] = compare(frequency, values(b, "f_in"), rtol=0, atol=0)
        self.report["timestreams"].append(case)
        self.save()
        print(name, json.dumps({k: v["match"] for k, v in case.get("comparisons", {}).items()}),
              "exit", old_result["returncode"], new_result["returncode"], flush=True)
        return case

    def sweep_case(self, source, name=None):
        name = name or source.stem
        old, new, fit = (self.root / f"{name}-{s}" for s in ("old.nc", "new.nc", "fit.ecsv"))
        old_result = self.run(name + "-old", [self.args.legacy, source, "--grppiex", "seq", "-l", "info",
                                              "--output_processed", old, "-o", fit])
        new_result = self.run(name + "-new", [self.args.native, "sweep", source, "-o", new])
        case = {"input": str(source), "input_sha256": fingerprint(source),
                "legacy_returncode": old_result["returncode"], "native_returncode": new_result["returncode"]}
        if old_result["returncode"] == new_result["returncode"] == 0:
            with netCDF4.Dataset(old) as a, netCDF4.Dataset(new) as b, netCDF4.Dataset(source) as raw:
                blocks = values(b, "bin_block")
                last = int(blocks.max())
                selected = blocks == last
                case["native_blocks"] = len(b["blocks/index"]["block"])
                case["compared_block"] = last
                case["only_last_complete_block_reduced"] = bool(np.all(selected))
                case["comparisons"] = {
                    new_key: compare(values(a, old_key), values(b, new_key)[selected], rtol=0, atol=0)
                    for old_key, new_key in (("Data.Kids.Is", "i"), ("Data.Kids.Qs", "q"), ("Data.Kids.fs", "frequency_hz"))}
                # Independently establish that the compared block corresponds
                # to the legacy fixed-repetition partition of the raw samples.
                start = int(values(b["blocks/index"], "sample_start")[last])
                end = int(values(b["blocks/index"], "sample_end")[last])
                reps = int(np.asarray(raw["Header.Toltec.NumSamplesPerSweepStep"][:]).item())
                case["sample_range"] = [start, end]
                case["fixed_repetitions_match_probe_counts"] = bool(np.all(values(b, "acquired")[selected] == reps))
        self.report["sweeps"].append(case)
        self.save()
        print(name, json.dumps({k: v["match"] for k, v in case.get("comparisons", {}).items()}), flush=True)
        return fit


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--legacy", type=lambda s: Path(s).resolve(), required=True)
    parser.add_argument("--native", type=lambda s: Path(s).resolve(), required=True)
    parser.add_argument("--reference", type=lambda s: Path(s).resolve(), required=True,
                        help="tolteca_test_data/data_lmt/toltec directory")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    check = Comparison(args)
    base = args.reference
    # One single-block target, a VNA scan, and all available ROACH tune files.
    sweeps = [base / "tcs/toltec0/toltec0_110246_000_0001_2023_06_03_10_27_11_targsweep.nc",
              base / "tcs/toltec0/toltec0_110245_000_0001_2023_06_03_10_23_49_vnasweep.nc"]
    sweeps += sorted(base.glob("tcs/toltec*/toltec*_110248_*_tune.nc"))
    modern_tune = base / "tcs/toltec0/toltec0_131289_000_0001_2025_03_19_12_24_21_tune.nc"
    sweeps.append(modern_tune)
    check.report["expected_sweep_inputs"] = list(map(str, sweeps))
    check.save()
    fit = None
    for path in sweeps:
        generated = check.sweep_case(path)
        if path == modern_tune:
            fit = generated
    # Reconstruct the first acquisition-time invocation while the second
    # header slot is reserved but has no detector samples yet.
    first = snapshot(modern_tune, 1770, check.root / "first-sweep-snapshot")
    check.report["expected_sweep_inputs"].append(str(first))
    check.sweep_case(first, "first-sweep-snapshot")
    old_time = base / "ics/toltec0/toltec0_011367_000_0000_2020_07_16_20_41_03_timestream.nc"
    check.time_case("header-2020-original", old_time,
                    note="Original lacks attenuation metadata required by legacy output writer.")
    copy_dir = check.root / "metadata-only-copy"
    copy_dir.mkdir()
    copied = copy_dir / old_time.name
    shutil.copy2(old_time, copied)
    added = []
    with netCDF4.Dataset(copied, "a") as dataset:
        for name in ("Header.Toltec.SenseAtten", "Header.Toltec.DriveAtten"):
            if name not in dataset.variables:
                dataset.createVariable(name, "f8", ())[:] = 0.0
                added.append(name)
    with netCDF4.Dataset(old_time) as original, netCDF4.Dataset(copied) as modified:
        assert original.dimensions.keys() == modified.dimensions.keys()
        for name in original.variables:
            np.testing.assert_array_equal(values(original, name), values(modified, name))
    check.report["metadata_only_copy"] = {"original": str(old_time), "copy": str(copied),
                                          "added_zero_scalars": added,
                                          "all_original_variable_values_unchanged": True}
    check.time_case("header-2020-comparable", copied, note="Only missing output metadata added; all original variable values unchanged.")
    invalid_header = base / "ics/toltec0/toltec0_018230_111_0000_2024_05_20_13_40_08_timestream.nc"
    modern_time = base / "tcs/toltec0/toltec0_131289_000_0002_2025_03_19_12_25_40.nc"
    for name, path in (("header-2024", invalid_header), ("header-2025", modern_time)):
        check.time_case(name, path, note="Zero-gain header: retain all channels with NaN x/r and invalid_calibration flags.")
    # Reuse the exact fit report produced by the legacy executable in both
    # solvers. The all-channel case is the acquisition gate; explicit selection
    # below is only an additional low-level API/ordering check.
    table = Table.read(fit, format="ascii.ecsv")
    fields = ["f_in", "fp", "Qr", "Qc", "fr", "A", "normI", "normQ", "slopeI", "slopeQ", "interceptI", "interceptQ"]
    valid = np.all([np.isfinite(table[name]) for name in fields], axis=0)
    for name in ("f_in", "fp", "Qr", "Qc", "fr"):
        valid &= np.asarray(table[name]) > 0
    valid &= np.asarray(table["normI"]) ** 2 + np.asarray(table["normQ"]) ** 2 > 0
    channels = np.flatnonzero(valid)
    check.report["legacy_fit"] = {"file": str(fit), "rows": len(table),
                                   "excluded_invalid_channels": np.flatnonzero(~valid).tolist(),
                                   "selection_policy": "finite model, positive frequencies/Qr/Qc, nonzero gain; not a fit-quality cut"}
    check.time_case("external-fit-all", modern_time, fit, note="Acquisition: preserve all input channels and source fit flags, including negative Qr.")
    check.time_case("external-fit-selected", modern_time, fit, channels,
                    note="Compare all samples for explicitly selected valid calibration rows.")
    check.time_case("external-fit-slice-chunk", modern_time, fit, channels[::-1],
                    old_extra=["--solver_sample_slice", "37:5000", "--solver_chunk_size", "1024"],
                    new_extra=["--samples", "37", "5000", "--chunk-samples", "1024", "--execution", "thr", "--threads", "2"],
                    note="Also test absolute sample slice, channel reversal and chunk/GrPPI execution.")
    check.report["summary"] = validate_report(check.report)
    check.save()
    print(json.dumps(check.report["summary"], indent=2), flush=True)
    return int(not check.report["summary"]["passed"])


if __name__ == "__main__":
    raise SystemExit(main())
