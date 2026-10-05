# Real sweep preparation benchmark

This measures the **actual current Tolteca `SweepReducer`**, then compares
its numerical outputs and elapsed time with a small native NetCDF-C/Eigen
implementation. It tests sweep preparation separately from nonlinear fitting.

See the [results](results/2026-10-04-macos-arm64.md),
[raw observations](results/2026-10-04-macos-arm64.json), and
[diagnostic call profile](results/preparation-profile.txt). The separate
[import audit](results/2026-10-04-import-audit.md) distinguishes interpreter
startup from dependencies pulled in by the current package structure.
The [optimistic Python comparison](results/2026-10-04-optimistic-python.md)
adds lean-stack and minimal-launcher measurements and clearly labeled
estimates for optimized preparation under the 13-process launch pattern.

## Run

From the Kidscpp repository root:

```sh
PYTHON=../../python/toltec_astro_dev/.venv/bin/python
"$PYTHON" design/benchmarks/sweep_prepare/build.py
"$PYTHON" design/benchmarks/sweep_prepare/run.py \
  --output design/benchmarks/sweep_prepare/results/local.json
```

The existing Python environment must provide the active `tolteca_datamodels`
package, NumPy, xarray, and netCDF4. The build uses the active C++ compiler and
`pkg-config` entries for Eigen and NetCDF; override `CXX`/`PKG_CONFIG_PATH` to
select another installed stack. No dependency installation is performed.
Builds and temporary binary validation products are under ignored `build/`.
Fixtures are read-only. `--manifest files.json` accepts an explicit JSON list
of 13 absolute input paths to replace the default corpus. The penultimate
entry is the representative file for single-job measurements.

The default corpus uses exact paths for 11 ROACH tune files from observation
110248, plus the 2025 ROACH-0 tune and target sweep from `tolteca_ref_data`.
ROACHs 5 and 10 are absent locally. Thus the burst is **13 separate jobs on
13 distinct files covering 11 ROACH identities**, not a complete telescope
acquisition. Each default input is validated before any timing. No fit-report
search is involved. The 2025 files are usable here despite having unusable
embedded fit parameters: preparation only needs their raw sweep samples and
frequency headers.

## Work and equivalence

The Python worker calls `open_toltec(..., engine="netcdf4")`, then
`SweepReducer()(ds, force=True)`. It constructs a `ReducedSweepView` and obtains
I, Q, unc_I, unc_Q, and per-channel frequencies. Each repeat reopens the source
and recomputes results. It does not reuse a previously reduced tree. This is
the reducer used by the generic `SweepReduce` step; the benchmark excludes
that step's external configuration/output framework.

Both implementations reduce **all recorded blocks**. This matches the
current generic reducer, which reduces before selecting a block. For the
representative tune there are two blocks, each with 177 frequency steps,
10 samples per step, and 632 channels: 3,540 × 632 raw I/Q pairs in total.

Both paths compute float64 means and population standard deviations
(`ddof=0`) for each LO step, preserve channel ordering, and produce the same
per-channel frequencies. Native reduction uses two-pass variance and reuses
the computed mean, avoiding cancellation from `E[x*x] - E[x]**2`. Descending
LO transitions delimit blocks, following the current Python rule; equal
consecutive LO values form a step. The native prototype requires equal step
counts between blocks and matching tone-header rows. It rejects packed/masked
NetCDF variables and nonfinite input; it is not a general replacement reader.

The Python implementation performs `np.unique`, creates a boolean selection
for each step, computes separate NumPy means/stddevs, and builds labeled
datasets including other recorded metadata. The native implementation
exploits contiguous step runs, scans the samples twice per step, and builds
plain numerical outputs with Eigen. Therefore this compares concrete
implementations, including differences in grouping, allocation, and metadata
handling; it does not isolate programming language as the only variable.

Validation compares every numerical output plus LO values and sample counts
on all 13 files. Frequencies, counts, and LO must match exactly; means/stddevs
are checked with `atol=1e-9`, `rtol=1e-12` in recorded I/Q units. All checked
values must be finite. These are experiment tolerances, not detector-quality
acceptance thresholds. The recorded run in fact matched every value exactly.

The historical C++ reducer in `refs/kidscpp/src/kids/toltec/ncfile.cpp`
selects a last sweep and forms means over header-derived fixed-size segments.
This experiment does **not** silently reproduce that narrower selection or
claim to execute the old executable. It matches today's Python all-block
mean/stddev contract, so a native timing advantage is not obtained by skipping
the first tune block or its uncertainty computation.

## Timing protocol

- Seven fresh-process runs per backend on the representative tune. The parent
  measures launch through process exit. Python records scientific/Tolteca
  imports, opening, the full reducer, and array handoff separately.
- Three resident sessions with six reopen/reduce calls each. The first call
  is discarded, leaving 15 file-to-prepared-array observations per backend.
- An additional Python mode eagerly loads I/Q and LO before calling the same
  reducer. This separates sample materialization from the remaining reduction
  and metadata work; its total is also recorded to show the effect of that
  altered reading pattern.
- Five bursts per backend, with 13 independently launched processes per burst.
  A parent thread pool only launches and reaps processes. Makespan is measured
  from the parent's launch epoch to the last successful process exit. There
  is no daemon, RPC, shared numerical state, or persistent worker in a burst.
  Launch spreads are recorded; starts are close, not barrier-synchronized.

Backend/file order is randomized with seed 20261004. Set numerical thread
budgets to one per job; Eigen threading is disabled. Compilation uses C++23,
`-O3`, `-ffp-contract=off`, and no fast-math or LTO. Input arrays are native
int32 in Python, with NumPy accumulating in float64; NetCDF-C converts to
float64 on native ingestion. The native input timer also includes finite-data
checks. Both paths allocate their outputs normally.

Diagnostic processes run **after** the primary measurements. Lightweight hooks
time NumPy mean/std/unique and NetCDF reads during the reducer. A separate
cProfile run identifies call sites; its instrumentation approximately doubles
runtime, so its absolute times are not used as the reported latency results.
Nested cumulative profile times must not be added.

Results include source hashes for both the experiment and the active Python
sweep/block/core modules, fixture hashes, build commands, versions, individual
trials, ranges, and medians. `sum_child_peak_rss_native` sums each child's
maximum RSS. It is not simultaneous aggregate memory or unique physical
memory; shared library pages can be counted in multiple processes.

All experiments run on a development Mac with warm OS file caches. CPU
placement, background activity, and power state are uncontrolled. Five bursts
do not establish a deadline or a tail-latency guarantee. Nothing here measures
fitting, checking/finding, fit acceptance, full production metadata handling
in C++, output persistence, or acquisition handoff. The result answers how
expensive current preparation is and how much a native preparation path can
save; it cannot establish preparation's fraction of the complete fitting job.
