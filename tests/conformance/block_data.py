"""Construct native block data from the independent fixture's compact columns."""
import numpy as np
from kidscpp import reduce as kr

def block_data(index, i, q, channels, tones, center, selected=None, storage=kr.BlockView):
    count = len(channels)
    nb = len(index.block_table)
    bc = {name: getattr(index.block_table, name) for name in index.block_table.units}
    bc["chan_start"] = np.arange(nb, dtype=np.int64) * count
    bc["chan_end"] = bc["chan_start"] + count
    pc = {name: getattr(index.probe_axis, name) for name in index.probe_axis.units}
    pc["f_sweep"] = pc["f_lo"] - center
    tones = np.asarray(tones, dtype=float).reshape(-1)
    axis = kr.ChanAxisTable(np.repeat(np.arange(nb, dtype=np.int64), count),
        np.tile(np.asarray(channels, dtype=np.int64), nb), tones, tones + center,
        np.ones(nb * count), np.zeros(nb * count), np.ones(nb * count, dtype=bool))
    index = kr.BlockIndex(index.samples, kr.BlockIndexTable(**bc), kr.ProbeAxisTable(**pc), axis)
    selected = selected or channels
    columns = [channels.index(c) for c in selected]
    return storage(index, np.ascontiguousarray(i[:, columns]),
                       np.ascontiguousarray(q[:, columns]), selected)
