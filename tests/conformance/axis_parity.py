"""Compare axis semantics, including the current peer's block metadata field."""
import numpy as np
from astropy import units as u


def compare_axis_table(native, peer, index):
    expected_fields = set(native.units)
    if native.dimension == "block":
        # Python moved the declared sweep size from acquisition metadata to
        # block rows. Native coverage has the same expected (not observed) count.
        assert set(peer.variables) == expected_fields | {"n_sweepsteps"}
        expected = [b.sweep_coverage.expected_probes for b in index.status.blocks]
        np.testing.assert_array_equal(peer.n_sweepsteps.values, expected)
    else:
        assert set(peer.variables) == expected_fields
    for name, unit in native.units.items():
        np.testing.assert_array_equal(getattr(native, name), peer[name].values)
        assert u.Unit(unit or "") == u.Unit(peer[name].attrs.get("units") or "")
