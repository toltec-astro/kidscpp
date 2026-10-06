"""Incremental file-table parity plus native completion/packet contract checks.

The Python peer currently has no completion or packet-status API. Those fields
are checked against hand-authored fixtures, never presented as peer parity.
"""
from pathlib import Path
import sys

import numpy as np
import pytest
import yaml
from astropy import units as u
from netCDF4 import Dataset
from xarray.backends.netCDF4_ import NetCDF4ArrayWrapper
from tollan.accessor.xarray import ensure_datatree
from tolteca_datamodels.toltec import open_toltec_kids
from tolteca_kids import BlockIdentify as PythonIdentify, SweepReduce as PythonReduce
from kidscpp import reduce as kr
from kidscpp.io import ToltecReader, AcquisitionOptions
from kidscpp.workflow import BlockIdentify

FIXTURES = Path(__file__).resolve().parents[1] / "conformance"
sys.path.insert(0, str(FIXTURES))
from tune_acquisition import create_empty, append_rows

ROLLING = yaml.safe_load((FIXTURES / "rolling-file-v1.yaml").read_text())


@pytest.mark.parametrize("prefilled_slots", [False, True])
def test_incremental_acquisition_tables_and_status(tune_path, tmp_path, monkeypatch, prefilled_slots):
    assert ROLLING["contract"] == kr.contract_version
    assert tune_path.name == ROLLING["source"]
    path = tmp_path / tune_path.name
    create_empty(tune_path, path)
    source_end = 0
    old_snapshots = []
    with ToltecReader(path) as reader:
        for stage in ROLLING["stages"]:
            rows = [row for row in range(source_end, stage["source_end"])
                    if row not in ROLLING["missing_source_rows"]]
            append_rows(tune_path, path, rows, populated_slots=2 if prefilled_slots else stage["populated_slots"],
                        controlled_counters=True)
            source_end = stage["source_end"]
            reader.refresh()
            assert reader.info.samples == stage["samples"], stage["id"]
            assert reader.info.acquisition_unlimited
            assert reader.info.tone_header_slots == 2
            snapshot = BlockIdentify()(reader)
            index = snapshot.index
            assert index.block_table.sample_end.tolist() == stage["block_ends"]
            assert len(index.probe_axis) == stage["probes"]
            assert len(index.chan_axis) == 633 * len(stage["block_ends"])
            assert sum(index.probe_axis.n_samples) == stage["samples"]
            old_snapshots.append((snapshot, stage["samples"]))
            for previous, extent in old_snapshots:
                assert previous.index.samples.end == extent
            # Fail if Python identification forces detector arrays to load.
            read = NetCDF4ArrayWrapper.__getitem__
            def no_iq(array, key):
                assert array.variable_name not in {"Data.Toltec.Is", "Data.Toltec.Qs"}
                return read(array, key)
            with open_toltec_kids(path) as source:
                with monkeypatch.context() as patch:
                    patch.setattr(NetCDF4ArrayWrapper, "__getitem__", no_iq)
                    tree = PythonIdentify()(ensure_datatree(source))
                    for native, node in ((index.block_table, "index"),
                                         (index.chan_axis, "chan"),
                                         (index.probe_axis, "probe")):
                        peer = tree[f"blocks/{node}"].dataset
                        assert set(native.units) == set(peer.variables)
                        for name, unit in native.units.items():
                            np.testing.assert_array_equal(getattr(native, name), peer[name].values)
                            assert u.Unit(unit or "") == u.Unit(peer[name].attrs.get("units") or "")
                # Actual received LO/I/Q pairs survive missing records; no
                # nominal sweep grid is reconstructed by either reducer.
                for block in range(len(stage["block_ends"])):
                    start, end = int(index.block_table.sample_start[block]), int(index.block_table.sample_end[block])
                    window = kr.SampleRange(start, end)
                    samples = reader.read(window)
                    native = kr.SweepReduce(kr.SweepReduceConfig(blocks=[block]))(
                        samples.i, samples.q, index, reader.info.channels,
                        index.chan_axis.f_tone.reshape(len(index.block_table), -1),
                        reader.info.lo_center_hz, sample_window=window)
                    PythonReduce()(tree[f"blocks/{block}"])
                    peer = tree[f"blocks/{block}"].toltec_kids.sweep
                    for name, expected in (("i", peer.I), ("q", peer.Q),
                                            ("frequency_hz", peer.frequency),
                                            ("std_i", peer.unc_I), ("std_q", peer.unc_Q)):
                        np.testing.assert_allclose(getattr(native, name), expected.data.T,
                                                   rtol=1e-12, atol=1e-9, equal_nan=True)
            for policy in stage["policies"]:
                status = BlockIdentify(AcquisitionOptions(
                    completion=kr.CompletionEvidence(**policy["input"])))(reader).status
                assert [b.completion.name for b in status.blocks] == policy["sources"]
                assert status.last_complete_block == policy["last_complete_block"]
                assert status.ongoing_block == policy["ongoing_block"]
                assert [b.sweep_coverage.likely_complete for b in status.blocks] == stage["likely_complete"]
                assert status.packet_check.missing_packet_ids == stage["missing_packets"]
                assert status.packet_check.duplicates == status.packet_check.backwards == 0
            with Dataset(path) as file:
                assert [n for n, d in file.dimensions.items() if d.isunlimited()] == ["time"]
                if not prefilled_slots and stage["populated_slots"] < 2:
                    assert np.ma.getmaskarray(file["Header.Toltec.ToneFreq"][stage["populated_slots"]:]).all()
