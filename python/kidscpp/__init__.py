"""Optional Python interface built and installed by Kidscpp.

The reduce module loads only the array core. Import ``io`` or ``fitting``
explicitly to load the full native dependency closure. Tolteca is not required.
"""
from . import reduce

__version__ = reduce.build_info()["version"]
contract_version = reduce.contract_version
build_info = reduce.build_info

__all__ = ["reduce", "contract_version", "build_info", "__version__"]
