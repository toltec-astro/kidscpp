"""Serial native NetCDF reader and explicit ECSV calibration ingestion.

Readers support ``with`` and ``close()``. Returned snapshots/results own their
storage and survive closing or refreshing the reader.
"""
from ._native import AcquisitionInfo, AcquisitionOptions, SampleChunk, ToltecReader, read_calibration_ecsv

__all__ = ["AcquisitionInfo", "AcquisitionOptions", "SampleChunk", "ToltecReader", "read_calibration_ecsv"]
