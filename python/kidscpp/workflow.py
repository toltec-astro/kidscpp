"""Explicit processing steps with native I/O and GrPPI execution.

Importing this module loads the full native dependencies. ``kidscpp.reduce``
remains the lightweight, array-only numerical interface.
"""
from .reduce import BlockData, BlockView, SweepReduce, TimeStreamSolver
from ._native import (
    BlockIdentify, BlockIdentifyConfig, DataProdOutput, DataProdOutputConfig,
    SweepFitter, TimestreamReduce, TimestreamReduceConfig, Execution,
)

__all__ = ["BlockIdentify", "BlockIdentifyConfig", "BlockData", "BlockView", "SweepReduce",
           "TimestreamReduce", "TimestreamReduceConfig", "SweepFitter", "TimeStreamSolver",
           "DataProdOutput", "DataProdOutputConfig", "Execution"]
