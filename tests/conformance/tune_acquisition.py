"""Create read-only-reference-derived acquisition files for integration gates.

This is fixture construction, not block recognition or a scientific oracle.
Callers supply exact source rows and populated header slots. Classic NetCDF
retains the acquisition's single unlimited dimension and unwritten header fill.
"""
import numpy as np
from netCDF4 import Dataset

MODEL_VARIABLES = {"Header.Toltec.ModelParams", "Header.Toltec.ModelParamsHeader"}
MODEL_DIMENSIONS = {"modelParamsNum", "modelParamsHeaderItemSize"}


def create_empty(template, destination, *, copy_models=True):
    with Dataset(template) as source, Dataset(destination, "w", format="NETCDF3_CLASSIC") as out:
        source.set_auto_maskandscale(False)
        out.setncatts({name: source.getncattr(name) for name in source.ncattrs()})
        for name, dim in source.dimensions.items():
            if not copy_models and name in MODEL_DIMENSIONS:
                continue
            out.createDimension(name, None if dim.isunlimited() else len(dim))
        for name, var in source.variables.items():
            if not copy_models and name in MODEL_VARIABLES:
                continue
            attrs = {key: var.getncattr(key) for key in var.ncattrs()}
            fill = attrs.pop("_FillValue", None)
            dest = out.createVariable(name, var.dtype, var.dimensions,
                                      **({"fill_value": fill} if fill is not None else {}))
            dest.setncatts(attrs)
            dest.set_auto_maskandscale(False)
            if "time" not in var.dimensions and "numSweeps" not in var.dimensions:
                dest[...] = var[...]


def append_rows(template, destination, source_rows, *, populated_slots, copy_models=True,
                controlled_counters=False):
    """Append selected records, then populate only the supplied header slots."""
    rows = np.asarray(source_rows, dtype=np.intp)
    with Dataset(template) as source, Dataset(destination, "a") as out:
        source.set_auto_maskandscale(False)
        out.set_auto_maskandscale(False)
        start = len(out.dimensions["time"])
        for name, var in source.variables.items():
            if not copy_models and name in MODEL_VARIABLES:
                continue
            if "time" in var.dimensions and len(rows):
                assert var.dimensions[0] == "time"
                values = var[rows]
                if controlled_counters and name == "Data.Toltec.Ts":
                    values[:, 3] = 1000 + rows
                out[name][start:start + len(rows)] = values
            elif "numSweeps" in var.dimensions and populated_slots:
                out[name][:populated_slots] = var[:populated_slots]
