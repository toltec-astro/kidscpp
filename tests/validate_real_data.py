"""Optional independent scientific oracle; does not import Tolteca.

Usage: python validate_real_data.py KIDSCPP TIMESTREAM SWEEP
Requires NumPy and netCDF4, only for this optional real-data validation.
"""
import json
import pathlib
import subprocess
import sys
import tempfile

import netCDF4
import numpy as np


def array(dataset, name):
    return np.asarray(dataset[name][:], dtype=np.float64)


def main():
    exe, timestream, sweep = map(pathlib.Path, sys.argv[1:])
    report = {}
    with tempfile.TemporaryDirectory(prefix="kidscpp-validation-") as temp:
        temp = pathlib.Path(temp)
        # The historical fixture's model_params is known to use 2**19; pass
        # this explicitly. There is no historical default in the native core.
        subprocess.run([str(exe), "solve", str(timestream), "-o", str(temp / "time.nc"),
                        "--model_params_accumlen", "524288", "--chunk_samples", "1024"], check=True)
        with netCDF4.Dataset(timestream) as raw, netCDF4.Dataset(temp / "time.nc") as out:
            names = [bytes(row).split(b"\0")[0].decode().strip()
                     for row in raw["Header.Toltec.ModelParamsHeader"][:]]
            params = dict(zip(names, array(raw, "Header.Toltec.ModelParams")[0]))
            normalization = float(raw["Header.Toltec.AccumLen"][:]) / 524288.0
            iq = (array(raw, "Data.Toltec.Is") + 1j * array(raw, "Data.Toltec.Qs")) / normalization
            offset = params["interceptI"] + 1j * params["interceptQ"]
            offset += (params["f_in"] - params["fp"]) * (params["slopeI"] + 1j * params["slopeQ"])
            response = (iq - offset) / (params["normI"] + 1j * params["normQ"])
            inverse = (1 + 1j * params["A"]) / response / (2 * params["Qc"])
            x, r = array(out, "x"), array(out, "r")
            np.testing.assert_allclose(x, inverse.imag, rtol=1e-12, atol=1e-18)
            np.testing.assert_allclose(r, inverse.real, rtol=1e-12, atol=1e-18)
            assert np.all(out["flags"][:] == 0)
            report["timestream"] = {"values": int(x.size + r.size),
                                   "max_abs_error": float(max(np.max(abs(x-inverse.imag)), np.max(abs(r-inverse.real))))}
        subprocess.run([str(exe), "sweep", str(sweep), "--all_blocks", "-o", str(temp / "sweep.nc")], check=True)
        with netCDF4.Dataset(sweep) as raw, netCDF4.Dataset(temp / "sweep.nc") as out:
            lo = array(raw, "Data.Toltec.LoFreq")
            bounds = np.r_[0, np.flatnonzero(np.diff(lo) < 0) + 1, len(lo)]
            tone = array(raw, "Header.Toltec.ToneFreq")
            center = float(raw["Header.Toltec.LoCenterFreq"][:])
            i, q = array(raw, "Data.Toltec.Is"), array(raw, "Data.Toltec.Qs")
            expected = {key: [] for key in ("i", "q", "std_i", "std_q", "frequency_hz")}
            acquired = []
            for block, (begin, end) in enumerate(zip(bounds[:-1], bounds[1:])):
                probes = np.r_[begin, np.flatnonzero(np.diff(lo[begin:end]) != 0) + begin + 1, end]
                for start, stop in zip(probes[:-1], probes[1:]):
                    frequency = lo[start]
                    rows = np.arange(start, stop)
                    acquired.append(len(rows))
                    for key, value in (("i", i), ("q", q)):
                        expected[key].append(value[rows].mean(axis=0))
                        expected["std_"+key].append(value[rows].std(axis=0, ddof=0))
                    expected["frequency_hz"].append((tone[block] + center) + (frequency-center))
            for key, value in expected.items():
                np.testing.assert_allclose(array(out, key), value, rtol=1e-12, atol=1e-9)
            np.testing.assert_array_equal(out["acquired"][:], acquired)
            report["sweep"] = {"blocks": len(bounds)-1, "bins": len(acquired),
                               "values": sum(np.size(value) for value in expected.values())}
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
