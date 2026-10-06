"""Optional Python interface built and installed by Kidscpp.

The reduction module loads only the array core. Import ``io`` or ``fitting``
explicitly to load the full native dependency closure. Tolteca is not required.
"""
from . import reduction

__version__ = reduction.build_info()["version"]
contract_version = reduction.contract_version
build_info = reduction.build_info

__all__ = ["reduction", "contract_version", "build_info", "__version__"]
