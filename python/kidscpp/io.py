"""Serial native NetCDF reader and explicit ECSV model_params ingestion.

Acquisitions support ``with`` and ``close()``. Blocks retain shared source ownership;
explicit close disables reads and refresh requires new identification. Exported
indexes and loaded raw/reduced results survive close/refresh.
"""
from ._native import AcquisitionInfo, AcquisitionOptions, Block, Blocks, SampleChunk, ToltecAcquisition, read_model_params_ecsv

__all__ = ["AcquisitionInfo", "AcquisitionOptions", "Block", "Blocks", "SampleChunk", "ToltecAcquisition", "read_model_params_ecsv"]
