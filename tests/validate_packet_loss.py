"""Inject distributed loss into a COPY of a real tune; check received-pair reduction.

Requires numpy, netCDF4 and PyYAML. Original reference data are never modified.
"""

import argparse
import json
from pathlib import Path
import subprocess

import netCDF4
import numpy as np
import yaml


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", type=Path, required=True)
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    cli = str(args.native.resolve())
    commands = []

    def run(*argv):
        command = [cli, *map(str, argv)]
        result = subprocess.run(command, capture_output=True, text=True, check=True)
        commands.append({"argv": command, "stdout": result.stdout, "stderr": result.stderr})
        return result.stdout

    original_status = yaml.safe_load(run("status", args.input))
    assert original_status["packet_check"]["missing_packet_ids"] == 0
    copied = args.output / "distributed-loss.nc"
    with netCDF4.Dataset(args.input) as source:
        lo = np.asarray(source["Data.Toltec.LoFreq"][:])
        edges = np.r_[0, np.flatnonzero(np.diff(lo) != 0) + 1, lo.size]
        np.testing.assert_array_equal(np.diff(edges), np.full(len(edges) - 1, 10))
        keep = np.ones(lo.size, dtype=bool)
        keep[edges[:-1] + 4] = False  # interior loss in EVERY dwell, not a truncated tail
        time_dim = source["Data.Toltec.Is"].dimensions[0]
        with netCDF4.Dataset(copied, "w", format=source.data_model) as dest:
            dest.setncatts(source.__dict__)
            for name, dim in source.dimensions.items():
                dest.createDimension(name, None if dim.isunlimited() else len(dim))
            for name, var in source.variables.items():
                attrs = dict(var.__dict__)
                fill = {"fill_value": attrs.pop("_FillValue")} if "_FillValue" in attrs else {}
                target = dest.createVariable(name, var.datatype, var.dimensions, **fill)
                target.setncatts(attrs)
                var.set_auto_maskandscale(False)
                target.set_auto_maskandscale(False)
                values = var[...]
                if time_dim in var.dimensions:
                    values = np.compress(keep, values, axis=var.dimensions.index(time_dim))
                target[...] = values

    status = yaml.safe_load(run("status", copied, "--accept_sweep_heuristic"))
    assert status["last_complete_block"] == 1
    assert status["blocks"][1]["completion_source"] == "sample_coverage_heuristic"
    assert status["packet_check"]["missing_packet_ids"] == int(np.sum(~keep))
    for block in status["blocks"]:
        assert block["sweep_coverage"]["received_fraction"] == 0.9
        assert block["sweep_coverage"]["likely_complete"]
        assert not block["expected_samples_present"]
    reduced = args.output / "reduced.nc"
    run("sweep", copied, "-o", reduced, "--rolling", "--accept_sweep_heuristic")
    with netCDF4.Dataset(copied) as source, netCDF4.Dataset(reduced) as result:
        block = status["blocks"][1]
        selected = slice(block["sample_start"], block["sample_end"])
        lo = np.asarray(source["Data.Toltec.LoFreq"][selected])
        bounds = np.r_[0, np.flatnonzero(np.diff(lo) != 0) + 1, len(lo)]
        spans = list(zip(bounds[:-1], bounds[1:]))
        frequencies = lo[bounds[:-1]]
        for name in ("i", "q"):
            values = np.asarray(source[f"Data.Toltec.{name.upper()}s"][selected], dtype=float)
            expected = np.array([values[a:b].mean(axis=0) for a, b in spans])
            np.testing.assert_allclose(result[name][:], expected, rtol=1e-14, atol=1e-12)
        tones = np.asarray(source["Header.Toltec.ToneFreq"][1])
        np.testing.assert_array_equal(result["frequency_hz"][:], frequencies[:, None] + tones)
        np.testing.assert_array_equal(result["chan"][:], np.arange(len(tones)))
        np.testing.assert_array_equal(result["acquired"][:], np.full(len(frequencies), 9))
        assert yaml.safe_load(result.acquisition_status) == status
    report = {"passed": True, "input": str(args.input.resolve()),
              "removed_records": int(np.sum(~keep)), "status": status,
              "original_status": original_status, "commands": commands}
    (args.output / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps({"passed": True, "removed_records": report["removed_records"],
                      "reduced_block": 1, "channels_preserved": len(tones)}))


if __name__ == "__main__":
    main()
