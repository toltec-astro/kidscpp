"""Recreate the review figure from compare_fitting.py's saved audit directory.

Usage: python plot_review.py AUDIT_DIRECTORY OUTPUT.png
Requires Matplotlib in addition to the audit script's scientific dependencies.
"""
import importlib.util
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from astropy.table import Table
from netCDF4 import Dataset

source = Path(__file__).resolve().parents[3] / 'tests/compare_fitting.py'
spec = importlib.util.spec_from_file_location('audit', source)
audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(audit)
root, output = map(Path, sys.argv[1:])
report = json.loads((root/'report.json').read_text())
cases = []
for index, case in enumerate(report['cases']):
    folder = root/f'case-{index:02d}'
    new = Table.read(folder/'fit.ecsv')
    for channel in case['residuals']['input_window']['worse_by_10_percent']:
        if new['flag'][channel] == 0:
            cases.append((folder, channel, Path(case['input']).name.split('_')[0]))
if not cases:
    raise SystemExit('No unflagged weighted-residual review cases.')
fig, axes = plt.subplots(len(cases), 3, figsize=(14, 4*len(cases)), layout='constrained', squeeze=False)
for row, (folder, channel, roach) in enumerate(cases):
    old, new = Table.read(folder/'old.ecsv'), Table.read(folder/'fit.ecsv')
    with Dataset(folder/'sweep.nc') as ds:
        f = np.asarray(ds['frequency_hz'][:])
        y = np.asarray(ds['i'][:])+1j*np.asarray(ds['q'][:])
    po, pn = audit.prediction(old, f)[:, channel]/1e6, audit.prediction(new, f)[:, channel]/1e6
    v = y[:, channel]/1e6
    x = (f[:, channel]-float(new['f_in'][channel]))/1e3
    ax = axes[row, 0]
    ax.scatter(v.real, v.imag, s=9, c=x, cmap='viridis', label='Received means')
    ax.plot(po.real, po.imag, color='#d97919', label='v1')
    ax.plot(pn.real, pn.imag, color='#2166ac', label='v3')
    ax.set(xlabel='I (10⁶ ADC)', ylabel='Q (10⁶ ADC)', title=f'{roach}, channel {channel}: I/Q')
    ax.legend(fontsize=8)
    for col, part, label in [(1, np.real, 'I'), (2, np.imag, 'Q')]:
        ax = axes[row, col]
        ax.scatter(x, part(v), s=9, color='#444444')
        ax.plot(x, part(po), color='#d97919'); ax.plot(x, part(pn), color='#2166ac')
        for table, color in [(old, '#d97919'), (new, '#2166ac')]:
            ax.axvline((table['fr'][channel]-table['f_in'][channel])/1e3, color=color, linestyle=':', alpha=.8)
        ax.axvline(0, color='gray', linewidth=.7)
        ax.set(xlabel='Frequency offset from input tone (kHz)', ylabel=f'{label} (10⁶ ADC)', title=f'{label} versus frequency')
        ax.grid(alpha=.15)
fig.suptitle('Unflagged local-fit disagreements\nDotted lines show fitted resonance frequencies; these fits need scientific review', fontsize=13)
fig.savefig(output, dpi=140)
