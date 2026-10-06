# Legacy and v3 acquisition fitting comparison

Measured October 6, 2026 on local macOS arm64, 12 logical CPUs. Native runtime
source is **`6875806`**, rebuilt with clean revision metadata, Clang 20 Release
`-O3 -DNDEBUG`, Eigen 3.4 and Ceres 2.2. The actual legacy binary identifies as
`789f10c-dirty (2024-10-22T09:55:23)`; its original build directory also records
Release `-O3 -DNDEBUG`. This compares the available executables and their
dependency stacks, not an isolated compiler or abstraction change.

The [raw results](legacy-v3-6875806-macos.json) record binary hashes, the source
revision, runner hash, input hashes, per-process CPU time/peak RSS, launch/exit
offsets, stage measurements and every repetition. The
[runner](../../../tests/acquisition_benchmark/compare.py) uses the production
CLIs and the installed native profiling consumer; no alternative fitter is used.

## Workload and measurements

The same 13 distinct files are processed serially and with 13 independent
processes in flight. They contain **6,015 channels**, 264–633 per file: eleven
ROACH tunes from observation 110248, plus the ROACH-0 tune from 131289 and a
ROACH-11 target sweep from 110247. ROACHs 5 and 10 are missing from this reference
set, so this is not a complete thirteen-ROACH observation. Each invocation
reduces and fits its latest completed sweep, preserving every tone row.

| Executable / channel workers | Median process, serial runs | All 13 files serially | Median 13-process burst | Largest process peak RSS in bursts |
| --- | ---: | ---: | ---: | ---: |
| Legacy / 1 | 517.5 ms | 7.180 s | 1.127 s | 38.9 MiB |
| v3 / 1 | 374.7 ms | 5.206 s | 0.979 s | 46.0 MiB |
| v3 / 2 | 221.4 ms | 3.033 s | 0.806 s | 46.5 MiB |

With one worker, native burst completion is about **13% shorter** than legacy
in this run; two workers give about **29% shorter** completion. The native
one-worker serial batch is about **27% shorter**. Native peak per-process RSS
is about **7 MiB higher**. For bursts, sums of individual process peaks are
423.9 MiB (legacy), 505.0 MiB (v3/1) and 511.4 MiB (v3/2). These sums are upper
bounds, not simultaneous unique-memory measurements; shared pages may be
counted several times.

Three repetitions of each configuration use a fixed shuffled order. Observed
burst ranges are 1.079–1.237 s (legacy), 0.928–1.082 s (v3/1), and 0.754–0.834 s
(v3/2). The first two ranges overlap. These are descriptive local measurements,
not a confidence interval or a production speed guarantee. The acquisition
default remains one channel worker per process.

## Native stage attribution

These medians come from a separate installed API consumer calling the same
`BlockIdentify`, `read_block`, `SweepReduce`, `SweepFitter` and `DataProdOutput`
operations. The CLI timings above include process startup through exit and
remain the end-to-end measurements.

| Stage, one channel worker | Serial process median | During 13-process bursts |
| --- | ---: | ---: |
| Open and metadata | 1.6 ms | 1.9 ms |
| BlockIdentify, axes and diagnostics | 3.1 ms | 5.5 ms |
| Read selected I/Q and time | 3.2 ms | 7.0 ms |
| SweepReduce | 2.6 ms | 3.8 ms |
| Gainlintrend fitting | 350.0 ms | 518.8 ms |
| ECSV output | 5.5 ms | 5.9 ms |
| Outside the timed stages | 14.2 ms | 16.6 ms |

Medians are computed independently and need not add to a median total.
The last row includes loading, timer-report output, destruction, exit and parent
observation latency; it is not a separately measured startup cost. Preparation
accounts for about 10.5 ms serially and 18.2 ms during bursts (sums of stage
medians). Fitting is the next useful profiling target. These data do not justify
changing model equations, Ceres convergence settings or scientific semantics.

## Product validation

- Before timing, all 13 native/legacy outputs retain identical input tone
  frequencies, row counts/order and fit flags. Maximum handoff-frequency
  difference is **0.177204 Hz**, below the existing 1 Hz comparison threshold.
- The existing model comparator evaluates both fitted reports against the
  native reduced received frequency/I/Q pairs under a common caller-tone
  Lorentz window. The largest native/legacy weighted residual-RMS ratio is
  **1.000000003853**. Report metadata includes per-file median and maximum ratios.
- The profiling consumer matches native CLI ECSV columns exactly, excluding
  elapsed `fit_seconds`. Every one of the **390 timed output reports** is
  compared with its executable's sequential warmup reference; native threaded
  output uses the same sequential native reference. Checks run outside timers.
- Every reference input hash is unchanged after the run. Native writes its
  typed model ECSV, while legacy writes the old report; both perform the
  acquisition handoff work, without optional reduced-NetCDF or axis outputs in
  the timed runs. Native output contains additional diagnostics/schema metadata.

## Reproduce and limits

Build/install the native Release targets and the consumer as described in the
[earlier native benchmark](README.md#reproduce), then use the scientific Python
environment with NumPy, Astropy and netCDF4:

```sh
python tests/acquisition_benchmark/compare.py \
  --data_root ../tolteca_test_data \
  --native build-native/install/bin/kidscpp \
  --legacy /absolute/path/to/legacy/kids \
  --profile build-native/acquisition_benchmark/kids_acquisition_profile \
  --output /tmp/acquisition-comparison.json --repeats 3
```

Warmup validates each executable on each file before timing. Filesystem caches
are warm. The runner fixes `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS` and
`VECLIB_MAXIMUM_THREADS` to 1; explicit native GrPPI workers vary separately.
It bounds execution to 1 or 13 child processes and uses POSIX `wait4` for usage,
with 1 ms completion polling and a 180 s per-process timeout. Observation delay
is included in wall times. All task builds, tests and slide renderers finished
before measurement. Outputs reside in temporary directories and are removed.

This is not a measurement on the acquisition host or its storage, a cold-cache
benchmark, or evidence about Python preparation/import costs, rolling-update
latency, network storage, or a complete 13-ROACH observation. It also does not
attribute the legacy/native difference to the API refactor alone. No runtime
optimization or default thread-budget change was made for this measurement.
