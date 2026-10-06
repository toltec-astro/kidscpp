# Thirteen independent acquisition processes

The current `6875806` checkpoint has a new
[legacy/v3 serial and concurrent comparison](legacy-v3-6875806-macos.md), with
per-process memory, native stage attribution and product checks. The measurements
below remain the earlier `fd4c558` record.

Measured October 6, 2026 on macOS arm64 with 12 logical CPUs, Clang 20 Release
`-O3 -DNDEBUG`, Eigen 3.4 and Ceres 2.2. Scientific code is the `fd4c558` API
checkpoint. No scientific kernel or default worker count changed for this test.

The input manifest in [results-macos.json](results-macos.json) has 13 **distinct
files**, containing 264–633 channels. Eleven are ROACH tune files from observation
110248; the other two are a ROACH-0 tune from 131289 and a ROACH-11 target sweep
from 110247. ROACHs 5 and 10 are absent from this reference observation. This is
not claimed as a complete 13-ROACH dataset. An attempted 130764 ROACH-11 tune
was excluded because its declared `NumSweepSteps` fails native validation.

## Actual CLI results

Each burst launches 13 independent `kidscpp fit` processes, with all rows and
channels retained and the default latest-complete-block selection. The figures
include process startup, input, fitting, ECSV output and exit.

| Channel workers per process | Median burst completion | Slowest observed job | Largest job peak RSS | Sum of job peaks, upper bound |
| --- | ---: | ---: | ---: | ---: |
| 1 (`seq`) | 0.918 s | 0.937 s | 45.9 MiB | 504.2 MiB |
| 2 (`thr`) | 0.779 s | 0.721 s | 46.4 MiB | 510.0 MiB |

Three bursts per configuration were recorded, alternating worker-budget order.
The slowest job is a maximum across runs; burst completion is a median and also
includes the spread in launch times. Peak RSS comes from `wait4`; the sum of
individual peaks is an upper bound, not measured simultaneous unique memory.
Shared library pages may be counted more than once in that sum.

The two-worker median burst was about 15% shorter on this host. Three local
warm-cache repetitions do not establish a deployment-wide optimum or confidence
interval. The acquisition default remains one worker per process.

## Stage attribution

A separate [installed-core consumer](../../../tests/acquisition_benchmark/main.cpp)
calls the production BlockIdentify, SweepReduce, SweepFitter and DataProdOutput
operations with the same selections and options. Its figures attribute work;
they are not substituted for actual CLI startup measurements above.

| Stage, one worker per process | Median per job |
| --- | ---: |
| Open and file metadata | 1.83 ms |
| BlockIdentify, axes and diagnostics | 5.56 ms |
| Read selected I/Q and time | 5.77 ms |
| SweepReduce | 3.31 ms |
| SweepFitter | 478.80 ms |
| ECSV output | 5.95 ms |
| Outside the timed stages | 14.69 ms |

Medians are computed independently and need not sum to the median total.
The final row includes loader/startup, timer-report output, destruction, process
exit and parent observation delay; it is **not** an isolated import/startup cost.
The C++ preparation stages are much smaller than fitting in this workload.
Optimization effort should therefore start with fitting and resource budgets.
This benchmark does not compare Python preparation or justify changing model
semantics, Ceres settings, or the process-based acquisition architecture.

The consumer and CLI agree exactly on every ECSV column except nondeterministic
`fit_seconds`, for all 13 inputs. Every recorded burst's outputs, including the
two-worker runs, are compared with the sequential CLI reference outside the
timed interval. Input files remain read-only; outputs use temporary directories.

## Reproduce

The runner requires Python with NumPy, Astropy and netCDF4, plus POSIX `wait4`.
Configure the profiling consumer against the same installed Kidscpp/dependency
prefixes and compiler as the CLI:

```sh
cmake -S tests/acquisition_benchmark -B build-native/acquisition_benchmark \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_COMPILER="<native build compiler>" \
  -DCMAKE_PREFIX_PATH="<Kidscpp install and native dependency prefixes>"
cmake --build build-native/acquisition_benchmark
python tests/acquisition_benchmark/run.py \
  --data-root ../tolteca_test_data \
  --profile build-native/acquisition_benchmark/kids_acquisition_profile \
  --cli build-native/install/bin/kidscpp \
  --output design/benchmarks/acquisition-13/results-macos.json \
  --repeats 3 --threads 1 2
```

One validation/warmup invocation of each executable per input precedes timed
bursts. Filesystem caches are warm. The runner sets `OMP_NUM_THREADS`,
`OPENBLAS_NUM_THREADS`, and `VECLIB_MAXIMUM_THREADS` to 1; explicit GrPPI channel
workers are varied independently. All build/browser/test jobs finished before
measurement. These are local filesystem results, not cold-start, network-storage,
controller scheduling or telescope-throughput measurements.
