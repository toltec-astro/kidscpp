# Optimistic Python acquisition preparation estimates

For the confirmed acquisition design of 13 fresh, independent processes,
native C++ remains the strongest baseline. Even optimistic Python preparation
estimates retain appreciable startup costs. Python can stay inexpensive as a
thin caller when the actual file processing and numerical work are native.

This comparison covers **raw sweep file to prepared numerical arrays through
process exit**. It excludes fitting, required downstream quality checks,
calibration output, and acquisition acknowledgment. It is not a prediction
of the complete acquisition speedup or a theoretical minimum for Python.

## Summary table

All times are milliseconds on the development Mac; smaller is better.
The 13-job column is time until the last job exits, not per-file time.

| Implementation | One fresh job | 13 fresh jobs | Evidence |
| --- | ---: | ---: | --- |
| Current Python and Tolteca | 1,997 | 3,507 | Earlier measured preparation baseline |
| Optimized Python retaining xarray | **480–550** | **900–1,100** | Optimistic estimate from measured startup plus assumed preparation budgets |
| Lean Python using NumPy and direct netCDF4 ingestion | **140–180** | **270–400** | Optimistic estimate from measured startup plus assumed preparation budgets |
| Minimal Python launcher handing all work to native C++ | **48** | **95** | Newly measured, using `os.execv` |
| Native C++ launched directly | **27** | **61** | Newly measured using the same native prototype |

The current Tolteca path assembles richer metadata than the native prototype.
The optimized estimates assume only the same numerical outputs as native,
with lightweight metadata handling. They require a deliberately different
import and preparation architecture, not just changes to import statements.
The Python launcher row performs **all preparation in C++** and does not
import the scientific Python stack. Replacing its interpreter with the native
executable preserves independent jobs without a persistent service or an
extra resident parent process.

## Measured startup anchors

The additional experiment runs nine fresh single processes per case and five
13-process bursts per case, in shuffled order. The import-only cases do not
open a data file. Each native and Python-launcher job processes a real file
using the existing native prototype. Numerical thread limits remain one.

| Newly measured case | One process median | 13-process median | Observed burst range |
| --- | ---: | ---: | ---: |
| NumPy plus netCDF4, imports only | 115.7 | 216.4 | 203.7–235.1 |
| NumPy plus xarray plus netCDF4, imports only | 449.5 | 813.9 | 807.8–911.2 |
| Python launcher plus native preparation | 48.3 | 95.5 | 90.5–119.6 |
| Native preparation directly | 26.9 | 60.7 | 58.0–67.6 |

These process times include launch, initialization, and exit; the import
timers alone are 76.1 ms for NumPy/netCDF4 and 370.4 ms for the xarray stack.
The native results agree with the earlier 28.2 ms single-job and 64.0 ms burst
measurements within ordinary variation. The launcher adds approximately
21 ms to the single-job median and 35 ms to the burst median in this run.

The corpus is the same 13 distinct files covering 11 ROACH identities used
in the original experiment, with two additional ROACH-0 files substituting
for unavailable ROACHs. It is not a complete 13-ROACH acquisition. Warm OS
caches, uncontrolled CPU placement/background activity, and the development
machine limit extrapolation to deployment.

## How the estimates were constructed

The ranges are engineering budgets, **not measured optimized reducers,
statistical confidence intervals, or proven lower bounds**.

| Estimate | Measured process startup anchor | Assumed incremental preparation budget | Rounded estimate |
| --- | ---: | ---: | ---: |
| xarray single job | 449 ms | 30–100 ms | 480–550 ms |
| NumPy/netCDF4 single job | 116 ms | 25–65 ms | 140–180 ms |
| xarray 13-job burst | 814 ms | 80–280 ms | 900–1,100 ms |
| NumPy/netCDF4 13-job burst | 216 ms | 50–180 ms | 270–400 ms |

The assumed budgets are informed by the earlier real-file measurements:
native first preparation approximately 19 ms; native resident preparation
12 ms; current Python resident preparation 70 ms, including around 8 ms to
materialize I/Q/LO and around 18 ms of NumPy means/stddevs in a separate
diagnostic run. Lean preparation must avoid repeated Dataset updates,
unnecessary metadata reads, and per-step boolean gathers. The lower xarray
budget also assumes most numerical work occurs on arrays rather than through
labeled arithmetic.

The xarray estimate assumes backend selection and first-use initialization
are also optimized. The earlier timestream experiment observed approximately
334–340 ms for xarray's first open/read versus 12 ms when resident. Simply
removing Tolteca's eager imports may expose that initialization cost again;
the optimistic estimate requires avoiding that extra work, not forgetting
to time it. Required deferred imports must be charged when first used.

Burst budgets are assumptions about additional critical-path time under
contention, informed by the observed native bursts. They are not obtained by
multiplying a single-job time by 13. Initialization and reduction can overlap
across jobs and compete for resources, so adding these terms is a planning
model, not an exact concurrency calculation. Implemented optimized paths
must be remeasured with all required work present.

Even under these assumptions, native preparation is approximately 5–7 times
faster than lean NumPy/netCDF4 preparation for a fresh single job, and about
4–7 times faster for a 13-job burst. The much thinner Python-to-native launch
has only tens of milliseconds of extra cost. Already-running Python calling
native functions can approach native kernel performance, as the timestream
experiment showed, but it is a different lifecycle from 13 fresh acquisition
jobs and is not used to justify these estimates.

## Architecture consequence

Use a native acquisition path for raw NetCDF ingestion, sweep preparation,
resonator fitting, required acceptance checks, and calibration output, while
preserving 13 independent launches. Keep the shared numerical API available
to Python for in-memory use and diagnostics. Keeping Python as a caller does
not require loading xarray, Dask, SciPy, or the full Tolteca workflow in each
native acquisition job.

This is an architecture recommendation based on startup and preparation
evidence. Actual nonlinear fitting and acceptance remain to be measured. A
long fit would reduce the relative impact of the saved startup time, and any
Python-only checks required before observing must either be ported and
validated or counted in the acquisition critical path.

[Measurement script](../startup_envelope.py),
[raw new observations](2026-10-04-startup-envelope.json),
[original preparation results](2026-10-04-macos-arm64.md), and
[import attribution](2026-10-04-import-audit.md) accompany this comparison.
Run `startup_envelope.py` with the existing benchmark Python environment after
building the native prototype. No production Python or C++ code was changed.
