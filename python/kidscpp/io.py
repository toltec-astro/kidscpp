"""Serial native NetCDF reader and explicit ECSV model_params ingestion.

Acquisitions support ``with`` and ``close()``. Returned indexes and raw/reduced results own their
storage and survive closing or refreshing the reader.
"""
from ._native import AcquisitionInfo, AcquisitionOptions, SampleChunk, ToltecAcquisition, read_model_params_ecsv

__all__ = ["AcquisitionInfo", "AcquisitionOptions", "SampleChunk", "ToltecAcquisition", "read_model_params_ecsv"]
