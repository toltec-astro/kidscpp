"""Optional read-only comparison with the installed Python TolTEC mapper.

Usage: python validate_axes.py KIDSCPP RAW_SWEEP
Requires Tolteca, Astropy, NumPy and netCDF4. Does not modify Python sources.
"""
import pathlib
import subprocess
import sys
import tempfile

import netCDF4
import numpy as np
from astropy.table import QTable
from tolteca_datamodels.toltec import open_toltec


def main():
    exe, source = map(pathlib.Path, sys.argv[1:])
    with tempfile.TemporaryDirectory(prefix="kidscpp-axes-") as temp:
        temp = pathlib.Path(temp)
        output = temp / "sweep.nc"
        subprocess.run([
            str(exe), "sweep", str(source), "-o", str(output),
            "--block-output", str(temp / "block.ecsv"),
            "--chan-output", str(temp / "chan.ecsv"),
            "--probe-output", str(temp / "probe.ecsv"),
            # Full acquisition axes must survive numerical selection/reordering.
            "--channels", "5,2,9", "--blocks", "1,0",
        ], check=True)
        with open_toltec(source) as raw, netCDF4.Dataset(output) as product:
            view = raw.toltec_kids.blocks
            references = {"block": view.block_table, "chan": view.chan_axis_table,
                          "probe": view.probe_axis_table}
            for name, reference in references.items():
                actual = QTable.read(temp / f"{name}.ecsv", format="ascii.ecsv")
                assert actual.colnames == reference.colnames, (name, actual.colnames, reference.colnames)
                group = product["blocks"]["index" if name == "block" else name]
                for column in reference.colnames:
                    np.testing.assert_array_equal(actual[column], reference[column], err_msg=f"{name}.{column}")
                    assert getattr(actual[column], "unit", None) == getattr(reference[column], "unit", None)
                    assert actual[column].dtype == reference[column].dtype
                    np.testing.assert_array_equal(group[column][:], np.asarray(reference[column]))
                assert actual.meta["n_blocks"] == view.n_blocks
                assert actual.meta["roach"] == raw.toltec_kids.meta.roach
                assert actual.meta["array_name"] == raw.toltec_kids.meta.array_name
                print(f"{name}: {len(actual)} rows, {len(actual.colnames)} columns match Python, ECSV and NetCDF")


if __name__ == "__main__":
    main()
