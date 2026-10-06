"""Native acquisition indexing, sweep reduction and calibrated timestream solving.

BlockView borrows compatible CPU buffers and retains their owners. BlockData
owns an independent copy. Both use the same numerical operations, which release
the GIL. Do not mutate buffers during a call or resize them while a view exists.
Returned results own their arrays; read-only NumPy views keep the owner alive.
Coordinate and configuration records copy their inputs.
"""
from ._core import *  # noqa: F403 -- compiled public interface
