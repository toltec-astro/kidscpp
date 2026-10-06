"""Local tune/reduce/tune/reduce contract through actual Tlaloc components.

Recorded detector arrays are replayed with a controlled refined probe axis.
This tests handoff wiring, row preservation and model transport, not a simulated
ROACH response, controller scheduling, or DAC/LUT hardware upload.
"""
from pathlib import Path
import argparse
import hashlib
import json
import os
import subprocess
import sys
import tempfile

import numpy as np
from astropy.table import Table
from netCDF4 import Dataset
from kidscpp import reduce as kr
from kidscpp.io import ToltecAcquisition

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "conformance"))
from tune_acquisition import create_empty, append_rows


def call(args, **kwargs):
    result = subprocess.run([str(a) for a in args], capture_output=True, text=True, **kwargs)
    if result.returncode:
        raise RuntimeError(f"{args[0]} failed ({result.returncode}): {result.stdout}\n{result.stderr}")
    return result


def check_header(path, reports):
    with ToltecAcquisition(path) as reader:
        for slot, expected in enumerate(reports):
            model = reader.model_params_table(slot)
            descriptor = expected.meta["model_schema"]
            assert model.model.name == descriptor["name"]
            assert model.model.version == descriptor["version"]
            assert [(p.name, p.unit) for p in model.model.parameters] == [
                (p["name"], p["unit"]) for p in descriptor["parameters"]]
            assert model.channels == list(range(len(expected)))
            np.testing.assert_array_equal(model.f_in_hz, expected["f_in"])
            np.testing.assert_array_equal(model.f_out_hz, expected["f_out"])
            np.testing.assert_array_equal(model.fit_flags, expected["flag"])
            np.testing.assert_array_equal(model.parameters, np.column_stack(
                [expected[p["name"]] for p in descriptor["parameters"]]))
    with Dataset(path) as file:
        assert [key for key, dim in file.dimensions.items() if dim.isunlimited()] == ["time"]
        assert len(file.dimensions["numSweeps"]) == 2
        assert len(file.dimensions["modelParamsNum"]) == 3 + len(reports[0].meta["model_schema"]["parameters"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--kidscpp-cli", type=Path, required=True)
    parser.add_argument("--tlaloc-source", type=Path, required=True)
    parser.add_argument("--bridge", type=Path, required=True)
    parser.add_argument("--report", type=Path, required=True)
    args = parser.parse_args()
    template = args.data_root / "data_lmt/toltec/tcs/toltec0/toltec0_131289_000_0001_2025_03_19_12_24_21_tune.nc"
    adapter = args.tlaloc_source.resolve() / "scripts/reduce-kids.sh"
    env = {**os.environ, "KIDSCPP": str(args.kidscpp_cli.resolve())}
    with tempfile.TemporaryDirectory(prefix="kids-tune-cycle-") as temporary:
        root = Path(temporary)
        output = root / "products"
        output.mkdir()
        handoff = output / "targ_freqs.dat"
        link = root / "toltec0.nc"
        # The previous model comes from the actual recorded first header slot.
        with ToltecAcquisition(template) as reader, Dataset(template) as source:
            old = reader.model_params_table(0)
            previous = Table({"chan": np.asarray(old.channels, dtype=np.int64),
                              "f_in": old.f_in_hz, "f_out": old.f_out_hz,
                              "flag": np.asarray(old.fit_flags, dtype=np.int64)})
            previous["f_in"].unit = previous["f_out"].unit = "Hz"
            descriptor = {"name": old.model.name, "version": old.model.version,
                          "parameters": [{"name": p.name, "unit": p.unit} for p in old.model.parameters]}
            for c, parameter in enumerate(old.model.parameters):
                previous[parameter.name] = old.parameters[:, c]
                if parameter.unit:
                    previous[parameter.name].unit = parameter.unit
            previous.meta = {"schema": "kids.fit/1", "model": old.model.name,
                "model_schema": descriptor, "Header.Toltec.RoachIndex": 0,
                **{f"Header.Toltec.{name}": int(source[f"Header.Toltec.TargSweep{name}"][...])
                   for name in ("ObsNum", "SubObsNum", "ScanNum")}}
            center = reader.info.lo_center_hz
        previous_path = root / "previous.ecsv"
        previous.write(previous_path, format="ascii.ecsv")
        first_dir, second_dir = root / "first", root / "second"
        first_dir.mkdir(); second_dir.mkdir()
        first_file, second_file = first_dir / template.name, second_dir / template.name
        create_empty(template, first_file, copy_models=False)
        call([args.bridge.resolve(), first_file, previous_path, previous_path])
        append_rows(template, first_file, range(1770), populated_slots=1, copy_models=False)
        check_header(first_file, [previous, previous])
        # An intentionally unusable detector must keep its identity and tone.
        with Dataset(first_file, "a") as file:
            file["Data.Toltec.Is"][:, 1] = 0
            file["Data.Toltec.Qs"][:, 1] = 0
        link.symlink_to(first_file)
        command = ["bash", adapter, link, "-r", "--output", handoff, "--action", "targ_reduce"]
        call(command, env=env)
        first = Table.read(handoff, format="ascii.ecsv")
        assert first.meta["block"] == 0
        assert len(first) == 633 and first["flag"][1] != 0
        assert first["f_out"][1] == first["f_in"][1]
        np.testing.assert_array_equal(first["chan"], np.arange(633))
        first_path = root / "first.ecsv"
        first.write(first_path, format="ascii.ecsv")
        # Feed the accepted first report back through Tlaloc's real ECSV reader,
        # names/schema wire protocol and fixed-layout NetCDF header writer.
        create_empty(template, second_file, copy_models=False)
        append_rows(template, second_file, range(3540), populated_slots=2, copy_models=False)
        with Dataset(second_file, "a") as file:
            # Controller write_tones rounds baseband frequencies to DAC bins.
            # This fixture applies that documented mapping, without uploading.
            baseband = np.asarray(first["f_out"]) - center
            resolution = 488.28125
            tones = np.copysign(np.floor(np.abs(baseband / resolution) + .5), baseband) * resolution
            file["Header.Toltec.ToneFreq"][1] = tones
            file["Data.Toltec.Is"][:, 1] = 0
            file["Data.Toltec.Qs"][:, 1] = 0
        call([args.bridge.resolve(), second_file, previous_path, first_path])
        check_header(second_file, [previous, first])
        link.unlink(); link.symlink_to(second_file)
        call(command, env=env)
        final = Table.read(handoff, format="ascii.ecsv")
        assert final.meta["block"] == 1
        assert len(final) == 633 and final["flag"][1] != 0
        assert final["f_out"][1] == final["f_in"][1]
        np.testing.assert_array_equal(final["chan"], np.arange(633))
        np.testing.assert_array_equal(final["f_in"], tones + center)
        assert handoff.is_symlink() and handoff.resolve() == (output / template.with_suffix(".ecsv").name).resolve()
        # The final result belongs to the next acquisition; it must not replace
        # the first result in the header of the sweep that produced it.
        check_header(second_file, [previous, first])
        digest = hashlib.sha256(handoff.read_bytes()).hexdigest()
        with Dataset(second_file, "a") as file:
            file["Data.Toltec.LoFreq"][0] = 0
        failed = subprocess.run([str(a) for a in command], env=env, capture_output=True)
        assert failed.returncode != 0
        assert hashlib.sha256(handoff.read_bytes()).hexdigest() == digest
        # A different model and a different parameter count travel through the
        # same components. Evaluating an unknown model is intentionally refused.
        future_reports = []
        for slot, source in enumerate((previous, first)):
            table = source[["chan", "f_in", "f_out", "flag"]].copy()
            parameters = [("gain", ""), ("delay", "s"), ("long_parameter_name_preserved_without_truncation", "Hz")]
            table.meta["model"] = "FutureModel"
            table.meta["model_schema"] = {"name": "FutureModel", "version": 7,
                "parameters": [{"name": name, "unit": unit} for name, unit in parameters]}
            for c, (name, unit) in enumerate(parameters):
                table[name] = np.arange(633, dtype=float) + c + slot
                if unit: table[name].unit = unit
            path = root / f"future-{slot}.ecsv"
            table.write(path, format="ascii.ecsv")
            future_reports.append((table, path))
        future = root / "future.nc"
        create_empty(template, future, copy_models=False)
        append_rows(template, future, range(3540), populated_slots=2, copy_models=False)
        call([args.bridge.resolve(), future, *(path for _, path in future_reports)])
        check_header(future, [table for table, _ in future_reports])
        with ToltecAcquisition(future) as reader:
            try:
                kr.TimeStreamSolver(reader.model_params_table(1), reader.info.channels)
            except kr.ReductionError as error:
                assert error.code == "calibration"
            else:
                raise AssertionError("unknown model unexpectedly evaluated")
        result = {"input": str(template.resolve()), "tones": 633, "selected_blocks": [0, 1],
                  "retained_failed_channel": 1, "header_models": ["previous", "first_sweep"],
                  "atomic_failure_preserved_handoff": True, "future_model_parameter_count": 3,
                  "scope": "local adapter, ECSV, schema wire, NetCDF header and native readback; no controller or hardware"}
        args.report.parent.mkdir(parents=True, exist_ok=True)
        args.report.write_text(json.dumps(result, indent=2) + "\n")
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
