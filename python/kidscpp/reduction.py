"""Native acquisition indexing, sweep reduction and calibrated timestream solving.

Numerical calls borrow CPU arrays with the documented dtype/layout and release
the GIL. Callers must not mutate those inputs concurrently. Returned records own
their arrays; read-only NumPy views keep the owner alive. Small configuration
records copy their input arrays so later Python mutation cannot change a plan.
"""
from ._core import *  # noqa: F403 -- compiled public interface
