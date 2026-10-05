# Real-data timestream benchmark

This experiment compares the same header-calibrated I/Q → x/r calculation in
four configurations. It is independent of the production Kidscpp build.

| Configuration | File ingestion | Numerical calculation |
| --- | --- | --- |
| `xarray` | xarray with the netCDF4 engine | Labeled DataArray expressions, exact channel alignment |
| `numpy` | Same xarray loader | Vectorized NumPy expressions on its resident arrays |
| `python-eigen` | Same xarray loader | One in-process call to the Eigen kernel, borrowing NumPy buffers |
| `standalone-eigen` | NetCDF-C | The same compiled Eigen kernel in a native executable |

See [measured results](results/2026-10-04-macos-arm64.md) and the
[raw measurements](results/2026-10-04-macos-arm64.json).

## Reproduce

From the Kidscpp repository root, using the existing development environment:

```sh
PYTHON=../../python/toltec_astro_dev/.venv/bin/python
DATA=../tolteca_test_data/data_lmt/toltec/ics/toltec0/toltec0_011367_000_0000_2020_07_16_20_41_03_timestream.nc
INVALID=../../python/toltec_astro_dev/run/data_lmt/toltec/tcs/toltec0/toltec0_145609_000_0002_2025_10_31_09_27_57.nc

"$PYTHON" design/benchmarks/timestream/build.py
"$PYTHON" design/benchmarks/timestream/run.py "$DATA" \
  --invalid-fixture "$INVALID" \
  --output design/benchmarks/timestream/results/local.json
```

The build requires a GCC/Clang-compatible C++23 compiler and `pkg-config`
entries for `eigen3` and `netcdf`. Set `CXX` and `PKG_CONFIG_PATH` to select
another installed toolchain. Python needs NumPy, xarray, and netCDF4. Nothing
is installed or downloaded by these scripts. All binaries and temporary
validation arrays go in the ignored `build/` directory. Fixtures are opened
read-only. Raw JSON includes commands, versions, source/fixture hashes,
individual observations, and summary statistics.

For a quicker smoke run, add `--fresh-runs 1 --warm-sessions 1
--kernel-repeats 3 --pipeline-repeats 2`. This checks correctness but is too
small a timing sample for architectural decisions.

## Fixture and calibration

The selected real 2020 observation contains 4,883 samples and 653 channels
(3,188,599 I/Q pairs), about 10 seconds at 488.28125 Hz. Its NetCDF3 classic
file is 25,763,328 bytes. All model parameters come from block zero of
`Header.Toltec.ModelParams`, mapped by `ModelParamsHeader` names. The adapter
deliberately requires exactly one block rather than selecting one silently.
No fit-report directory search or external calibration is used.

The newer `tolteca_ref_data` 2025 observation has 7,802 samples × 632 channels,
but **all `normI`, `normQ`, and `Qc` values are zero**. Both languages reject
that calibration. It cannot supply a meaningful header-only inverse benchmark.
The 2024 timestream in `tolteca_test_data` also has zero gain and `Qc`.

The valid 2020 file has 33 channels with nonzero fit flags. All 653 channels
are included identically in this arithmetic benchmark; no claim is made that
all of their calibrations meet scientific quality criteria. The historical
header uses `Qc=1` with the gain carrying the normalization. Do not reinterpret
that parameterization as independently measured physical coupling factors.

For compatibility, the calculation uses the model's `f_in`, as the current
Kidscpp solver does. In this file, `ToneFreq + LoCenterFreq` differs from
`f_in` by up to 4,882.8125 Hz. This experiment preserves that convention; it
does **not** resolve the scientific choice of probe frequency after retuning.
The reader also preserves the default `AccumLen / 2**19` normalization and
legacy observation-number exception, using floating-point division. This
fixture has normalization exactly 1, so it cannot test the old integer-ratio
bug or the validity of the default calibration accumulation length.

## Arithmetic and validation

All configurations implement the staged formula in
[`solver.cpp`](../../../src/kids/timestream/solver.cpp), without the proposed
four-coefficient algebraic simplification:

```text
mi = interceptI + (f_in - fp) * slopeI
mq = interceptQ + (f_in - fp) * slopeQ
di = I / iq_norm - mi
dq = Q / iq_norm - mq
norm2 = normI**2 + normQ**2
u = (di * normI + dq * normQ) / norm2
v = (dq * normI - di * normQ) / norm2
d = (u*u + v*v) * Qc * 2
x = (u*A - v) / d
r = (v*A + u) / d
```

Inputs and outputs are contiguous, row-major float64 `(sample, channel)`
arrays. All paths allocate fresh outputs and temporary arrays for each call;
they do not cache solved results. Allocation is timed, while destruction of
returned result buffers is outside the kernel interval. Eigen fuses the
elementwise operations within each staged assignment. NumPy and xarray use
normal vectorized expressions; no per-sample Python loops are involved.

The standalone executable and the shared library link **the same `kernel.o`**.
Python calls it through a small `ctypes` C ABI, one call for the whole array,
without copying inputs. This is an invocation experiment, not a proposed
production binding/API. C++ uses `-O3 -std=c++23 -ffp-contract=off`, with no
fast-math, architecture-specific tuning flag, or LTO.

Before timing, the harness checks all x/r outputs from every configuration
against an independent complex inverse, and against the NumPy staged formula.
It requires finite outputs and uses `atol=1e-15`, `rtol=1e-10` as experiment
checks, not science acceptance criteria. The optional invalid fixture must be
rejected by all four configurations. Validation arrays are then deleted.

## Clocks and fairness

Each configuration runs sequentially at 128, 1,024, and all 4,883 samples,
always retaining all channels. The process schedule is shuffled with seed
20261004. Python scientific thread-pool environment limits are set to one;
Eigen internal threading is disabled. No GrPPI scheduling is being tested.

- **Fresh process:** Seven launches per size/configuration, measured by the
  parent from launch through exit. Each child loads once and solves once.
  This includes interpreter/dynamic-loader initialization, input setup,
  computation, reporting, and cleanup. It excludes result-file writing.
- **Resident kernel:** Three independent processes, each solving 16 times
  on the loaded arrays. Discard the first solve in each process and report
  the remaining 45 calls. This isolates kernel execution plus output/scratch
  allocation and, for the hybrid, the binding call.
- **Resident file-to-result:** After initialization, each of those three
  processes reopens, reloads, prepares, and solves the input five times.
  Each call builds new inputs/results. These 15 measurements exclude process
  startup but include recurring I/O and adapter costs; the native library or
  Python interpreter stays loaded. Result destruction follows the timer.

The Python `import_ms` timer covers NumPy, xarray, and netCDF4 imports. The
first `read_ms` includes **xarray's first-open initialization and metadata
construction**, not just storage I/O. `resident_read_ms` shows subsequent
opens in the same process. The harness does not import the full Tolteca
pipeline deliberately, although the installed environment and its xarray
backend plugins can affect initialization.

The input conversion belongs to ingestion: NetCDF-C reads int32 values into
double buffers directly; xarray/netCDF4 reads int32 and converts to contiguous
float64. These are the actual adapter paths, not byte-for-byte identical I/O
implementations. Both use NetCDF-C 4.9.3, but the Python wheel's bundled library
and Homebrew's native library are different builds. First-result time inside
the application excludes process startup/exit; use the parent's wall clock
for command invocation latency. Medians of individual phases need not sum
to the median of their total.

All timings use an already warm OS file cache. They are **not cold-disk
measurements**. CPU placement, system background load, and power state are
uncontrolled. The machine is a development Mac, not the acquisition host.
Individual observations, quartiles, ranges, and per-session kernel medians
are retained; seven launches cannot establish acquisition-tail percentiles.

This benchmark produces in-memory x/r plus a small JSON timing record. It
excludes sweep fitting, finder/checker diagnostics, PSD, output NetCDF/ECSV,
full production metadata work, and acquisition handoff. It does not execute
the currently shipped Kidscpp solver or demonstrate production speedups.
Further optimization should compare chunking/reused scratch buffers and
the prepared inverse in **both** languages before attributing every remaining
difference to language choice.
