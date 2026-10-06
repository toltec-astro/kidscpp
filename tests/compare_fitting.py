"""Audit real v1/v3 fits; v1 is the numerical compatibility oracle for this refactor.

Requires NumPy, Astropy and netCDF4 (the sibling scientific Python environment
is suitable). Writes fresh outputs, subprocess timings, hashes and per-channel
residual comparisons. Never modifies reference files. Use --benchmark-input
for interleaved full-process timing and a 13-process acquisition burst.
"""
import argparse
import concurrent.futures
import hashlib
import json
import platform
import shlex
import subprocess
import time
from pathlib import Path

import numpy as np
from astropy.table import Table
from netCDF4 import Dataset


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def prediction(table, frequency):
    p = {key: np.asarray(table[key]) for key in table.colnames}
    shape = p['Qr']/p['Qc']*(1+1j*p['A'])/(1+2j*p['Qr']*(frequency-p['fr'])/p['fr'])
    return ((p['normI']+1j*p['normQ'])*shape +
            (frequency-p['fp'])*(p['slopeI']+1j*p['slopeQ']) + p['interceptI']+1j*p['interceptQ'])


def quantiles(values):
    return dict(zip(('min', 'p50', 'p90', 'p99', 'max'),
                    map(float, np.percentile(np.asarray(values)[np.isfinite(values)], [0, 50, 90, 99, 100]))))


def run(command, logfile):
    start = time.perf_counter()
    with logfile.open('w') as stream:
        stream.write(shlex.join(list(map(str, command)))+'\n')
        stream.flush()
        process = subprocess.run(list(map(str, command)), stdout=stream, stderr=subprocess.STDOUT, timeout=180)
    elapsed = time.perf_counter()-start
    if process.returncode:
        raise RuntimeError(f'{command[0]} exited {process.returncode}; see {logfile}')
    return elapsed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--native', type=Path, required=True)
    parser.add_argument('--legacy', type=Path, required=True)
    parser.add_argument('--input', type=Path, nargs='+', required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--benchmark-input', type=Path)
    parser.add_argument('--repeats', type=int, default=5)
    parser.add_argument('--burst-repeats', type=int, default=3)
    args = parser.parse_args()
    args.native, args.legacy = args.native.resolve(), args.legacy.resolve()
    args.output.mkdir(parents=True, exist_ok=False)
    report = {'platform': platform.platform(), 'processor': platform.processor(),
              'native': str(args.native), 'native_sha256': sha(args.native),
              'legacy': str(args.legacy), 'legacy_sha256': sha(args.legacy),
              'native_version': subprocess.check_output([args.native, '--version'], text=True).strip(),
              'legacy_version': subprocess.check_output([args.legacy, '--version'], text=True).strip(),
              'defaults': 'v1 gainlintrend; median5/D21/two S21 passes; whole-channel Cauchy(2); Lorentz Qr=20000; seq (except native_thr4); fresh outputs',
              'burst_workload': '13 independent processes reading the same representative file; warm cache',
              'cases': [], 'timings': {}}
    def save():
        (args.output/'report.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    for index, source in enumerate(args.input):
        folder = args.output/f'case-{index:02d}'
        folder.mkdir()
        old = run([args.legacy, source, '--grppiex', 'seq', '-l', 'off', '-o', folder/'old.ecsv',
                   '--output_processed', folder/'old.nc'], folder/'old.log')
        new = run([args.native, '--log-level', 'off', 'fit', source, '-o', folder/'fit.ecsv', '--processed-output', folder/'sweep.nc'], folder/'new.log')
        legacy = Table.read(folder/'old.ecsv'); native = Table.read(folder/'fit.ecsv')
        with Dataset(folder/'sweep.nc') as data:
            f = np.asarray(data['frequency_hz'][:]); y = np.asarray(data['i'][:])+1j*np.asarray(data['q'][:])
        assert len(native) == len(legacy) == f.shape[1]
        np.testing.assert_array_equal(native['chan'], np.arange(len(native)))
        np.testing.assert_array_equal(native['f_in'], legacy['f_in'])
        # Compare under a common, caller-tone-centred objective; separately
        # report unweighted RMS so changing a fit window cannot hide errors.
        w = 1/(1+(2*(f-np.asarray(native['f_in']))*20000/np.asarray(native['f_in']))**2)
        old_error = np.abs(prediction(legacy, f)-y)**2
        new_error = np.abs(prediction(native, f)-y)**2
        ratios = {}
        for name, weight in (('unweighted', 1), ('input_window', w)):
            a = np.sqrt(np.mean(new_error*weight, axis=0)/2)
            b = np.sqrt(np.mean(old_error*weight, axis=0)/2)
            ratio = a/b
            ratios[name] = {'ratio': quantiles(ratio), 'worse_by_10_percent': np.flatnonzero(ratio>1.1).tolist(),
                            'native_rms': quantiles(a), 'legacy_rms': quantiles(b)}
        flags, counts = np.unique(native['flag'], return_counts=True)
        case = {'input': str(source.resolve()), 'input_sha256': sha(source), 'channels': len(native),
                'rows_and_input_order_preserved': True, 'native_flags': dict(zip(map(str,flags),map(int,counts))),
                'native_converged': int(np.sum(native['converged'])), 'native_usable': int(np.sum(native['usable'])),
                'fr_difference_hz': quantiles(np.abs(native['fr']-legacy['fr'])),
                'f_out_difference_hz': quantiles(np.abs(native['f_out']-legacy['f_out'])),
                'flag_mismatches': np.flatnonzero(native['flag'] != legacy['flag']).tolist(),
                'parameter_max_abs_error': {k: float(np.max(np.abs(native[k]-legacy[k])))
                                            for k in legacy.colnames if k != 'flag'},
                'residuals': ratios,
                'legacy_seconds': old, 'native_seconds': new}
        report['cases'].append(case); save()
        assert not case['flag_mismatches'], f"fit flags differ: {case['flag_mismatches']}"
        assert case['f_out_difference_hz']['max'] < 1, 'v1 handoff frequency differs by >=1 Hz'
        print(source.name, len(native), 'tones;', case['native_converged'], 'converged;',
              'weighted RMS ratio median', ratios['input_window']['ratio']['p50'], flush=True)
    if args.benchmark_input:
        # Warm filesystem cache; each measurement still starts a fresh process.
        # Acquisition handoff only for both programs (no optional diagnostics).
        folder = args.output/'timing'; folder.mkdir()
        def command(kind, tag):
            output = folder/f'{tag}.txt'
            if kind == 'legacy':
                return [args.legacy, args.benchmark_input, '--grppiex', 'seq', '-l', 'off', '-o', output]
            mode = ['--execution', 'thr', '--threads', '4'] if kind == 'native_thr4' else []
            return [args.native, '--log-level', 'off', 'fit', args.benchmark_input, '-o', output, *mode]
        for kind in ('legacy', 'native', 'native_thr4'):
            run(command(kind, kind+'-warmup'), folder/(kind+'-warmup.log'))
        for repeat in range(args.repeats):
            kinds = ['legacy', 'native', 'native_thr4']
            if repeat%2: kinds.reverse()
            for kind in kinds:
                tag = f'{kind}-{repeat}'
                duration = run(command(kind, tag), folder/(tag+'.log'))
                report['timings'].setdefault(kind, []).append(duration)
            save()
        for repeat in range(args.burst_repeats):
            for kind in (['legacy', 'native'] if repeat%2 == 0 else ['native', 'legacy']):
                def job(channel):
                    tag = f'burst-{kind}-{repeat}-{channel}'
                    return run(command(kind, tag), folder/(tag+'.log'))
                start = time.perf_counter()
                with concurrent.futures.ThreadPoolExecutor(max_workers=13) as pool:
                    durations = list(pool.map(job, range(13)))
                result = {'wall_seconds': time.perf_counter()-start, 'job_seconds': durations}
                report['timings'].setdefault(kind+'_burst13', []).append(result)
                save()
    save()


if __name__ == '__main__':
    main()
