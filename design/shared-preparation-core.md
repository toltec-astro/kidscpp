# Shared acquisition contract for C++ and Python

> The 2026-10-06 ordered-probe correction in [ACQ-07](cross-language-conformance.md#acq-07--reduction-preserves-received-frequencyiq-pairing) supersedes the grouping/optional-uncertainty proposals below. BlockIdentify owns the final probe axis; reduction always returns per-probe scatter. This document records earlier design exploration.

Use separate NumPy and Eigen implementations of acquisition indexing, sweep
grouping, frequency construction and numerical preparation under one tested
scientific contract. The [conformance design](cross-language-conformance.md)
defines module separation and superbuild integration. Within each language,
axis construction and numerical reduction consume one index/plan implementation;
between languages, compare those stages against shared fixtures and independent
expected results. Tolteca retains its xarray/DataTree and Astropy adapters.

Python isolation is for testing and maintainability. Kidscpp owns the
acquisition performance requirements; the Python refactor has no native-speed
or import-latency target. Keep the low-level Python functions in one place,
using established scientific operations and straightforward interfaces.

This is a proposed interface and migration design, not an implemented extraction.
It extends the [acquisition design](acquisition-fitting.md) and preserves the
standalone scientific CLI, Eigen, model/kind specialization, and GrPPI.

Tolteca's default implementation needs no new native extension or Kidscpp
installation. The earlier [compiled-core distribution research](python-distribution.md)
is retained for optional binding work, not as a requirement of ordinary use.

## What the existing Python code does

The responsibilities already have useful boundaries:

- [`_find_lo_block_slices`](../../../python/tolteca/src/tolteca_datamodels/toltec/kids/blocks.py)
  finds negative LO jumps when reset splitting is enabled.
- [`get_blocks` and `_read_probe_axis`](../../../python/tolteca/src/tolteca_datamodels/toltec/kids/core.py)
  build the block index, channel axis, and probe axis. Probe rows describe
  consecutive equal-LO runs with actual acquired sample counts and exclusive
  sample bounds. Building these axes reads LO/tone information without I/Q.
- [`SweepReducer`](../../../python/tolteca/src/tolteca_datamodels/toltec/kids/sweep.py)
  rediscovers blocks and uses `np.unique` to group LO frequencies for averaging.
  Even the block-scoped path calls back into reduction of its raw Dataset.
- [`ToltecAxisView`](../../../python/tolteca/src/tolteca_datamodels/toltec/axes.py)
  exposes the columnar axes as quantity-aware tables.

Block detection contributes to the probe axis, but they are not identical:
one block contains several probe dwells, and each dwell can contain many I/Q
samples across all channels. The probe table is also distinct from the full
channel-by-step frequency grid consumed by a fitter.

There are already two grouping semantics to reconcile. The probe axis keeps
consecutive runs in acquisition order. Reduction groups equal LO values and
sorts them within a selected reduction block. Revisiting a frequency can
therefore distinguish a physical probe dwell from a reduction bin, especially
when reset splitting is disabled. Additionally, acquisition indexing applies
automatic reset splitting to tune files; the generic reducer controls it
with its own option. Moving code into C++ must resolve these differences
explicitly rather than declare the current paths universally equivalent.

## Components and dependency direction

```mermaid
flowchart TD
    CLI[Standalone kidscpp CLI] --> IO[Native TolTEC file adapter]
    IO --> CPP[Kidscpp Eigen implementation]
    PY[Tolteca xarray and DataTree adapter] --> NP[Tolteca NumPy implementation]
    NP --> TABLE[Python xarray and Astropy views]
    CPP --> WRITE[Native NetCDF and ECSV writers]
    TEST[Shared contract and superbuild tests] -. verifies .-> CPP
    TEST -. verifies .-> NP
```

The numerical layer takes typed array views and options. It has no dependency
on Python, xarray, Pydantic, CLI parsing, or file discovery. TolTEC-specific
header interpretation and layout policies live in each domain layer;
NetCDF/YAML/ECSV decoding is an adapter. Within each implementation, file and
memory entry points use the same validation and normalization functions.
Cross-language tests verify their observable equivalence.

Logical components can initially be source groups under the existing `kids`
target, then become separate targets where packaging benefits. The CLI and
Citlali use the native reduction target. Tolteca's Python modules remain
independent of Kidscpp. The superbuild consumes both installed implementations
and records a tested revision pair and shared contract version.

## Small shared data contract

| Object | Meaning | Representative fields |
| --- | --- | --- |
| `AcquisitionIndex` | Immutable description of the observed blocks and probe dwells | Block IDs/kinds, sample ranges, probe-row ranges, channel IDs and per-block tone/header association |
| Probe rows within that index | One consecutive acquired LO dwell | `block`, `step`, `sample_start`, `sample_end`, `n_samples`, `f_lo`; optional `f_sweep` when a center is known |
| `SweepPlan` | Validated mapping from selected probe spans to output bins | Selected block/channel identities, source sample origin, bin ordering, grouping and reduction options |
| `ReducedSweep` | Owned numerical results aligned with the plan | I/Q means, optional population standard deviations, acquired/valid counts, channel IDs, bin-to-probe mapping and frequency coordinates |

Use plain owning records/column arrays and borrowed views; avoid reproducing
the DataTree in C++. A list of per-block results supports unequal step counts
without padding everything to a three-dimensional tensor. Rectangular data
can be stacked by the Python adapter when appropriate.

The probe table is a **projection of `AcquisitionIndex`**, not an independently
computed product. A Python QTable or xarray Dataset adds names, units, and
presentation to those columns. Native inspection/ECSV output reads the same
columns. Frequency construction belongs to the shared domain layer too:
preserve the existing `f_chan = f_tone + f_lo_center`,
`f_sweep = f_lo - f_lo_center`, and `frequency = f_chan + f_sweep` convention
until an explicitly validated revision changes it. The calibrated `f_in`
used by a timestream model remains a separate contract.

Useful invariants:

- Sample ranges are half-open and have an explicit source coordinate origin.
  A block detached from a file retains acquisition IDs and global bounds;
  a raw-array view supplies its row-zero offset. Channel reorderings such as
  `[10, 0, 5]` preserve IDs and reorder tone/calibration columns consistently.
- `n_samples` counts acquired rows in a dwell. Valid samples after masks or
  rejection are separate counts, potentially per channel. Header repetition
  counts do not override a truncated final dwell's observed count.
- Core frequency inputs use explicit Hz; unknown frequencies stay absent.
  A format adapter normalizes declared source units and documented legacy
  conventions. It does not guess units from magnitude.
- Current compatibility reduction uses float64 accumulation and population
  standard deviation (`ddof=0`), not standard error. Policies must specify
  nonfinite/masked data, one-sample bins, and invalid/empty bins explicitly.
- Plans validate source identity/axis association, sample bounds, channel
  ordering, and settings before use. Do not reuse a plan merely because a
  different observation has the same array shape. Persisted/reused plans
  need a source-axis identity or fingerprint and a contract version.

## Separate acquisition truth from reduction choices

Indexing records physical spans once. A named acquisition policy interprets
block boundaries from the observation kind, headers, explicit markers where
available, and LO behavior. The current negative-jump rule is a compatibility
policy for known formats, not a universal definition of a block.

`SweepPlan` decides which blocks/channels to use and whether to retain dwells
or aggregate matching frequencies within a chosen scope. The common case
has one contiguous span per output bin. An explicitly supported aggregation
can map a bin to several spans; it must not pretend those samples occupy one
continuous range. Rejection of an unsupported policy is preferable to silent
regrouping. Both Python and C++ use tested-equivalent option defaults and plan
builders; neither requires the other's implementation at runtime.

Neither path should rerun block discovery in the reducer. The same plan
feeds the kernel and describes the returned axis. This also lets inspection
finish before materializing large I/Q arrays.

Two existing assumptions need explicit treatment during migration:

1. Mixed sweep/timestream boundaries are currently deferred. A constant LO
   alone cannot distinguish a long sweep dwell from a timestream. Require
   usable acquisition metadata/markers or a caller-supplied boundary when
   the supported format does not determine the answer.
2. Current nominal/timestream indexing checks bounded endpoint windows and
   can assume a constant interior. Preserve this only as an explicit recorded
   policy for a supported format; sampled agreement is not a full scan.
   A strict mode scans all LO samples. Neither mode needs to read detector I/Q.

Do not attempt a universal event/data-model framework in the first migration.
Start with the recorded acquisition kinds and fixtures. If LO indexing later
becomes incremental, chunk boundaries must preserve an unfinished dwell and
absolute offsets, with results identical to indexing the whole LO array.

## File and memory entry points

Illustrative C++ operations, with details intentionally left to implementation:

```cpp
index = index_acquisition(header, lo_view, channel_layout, detection_options);
plan = prepare_sweep(index, selection, reduction_options);
result = reduce_sweep(iq_view, plan, execution_options);
fits = fit_sweeps(result.view(), fit_options, execution_options);
```

The native file workflow reads headers/LO, builds the index, reads selected I/Q
ranges, and calls those operations. Tolteca uses its Python equivalents.
A later optional native Python entry point can expose the compiled workflow
if a measured use case justifies its packaging requirements.

For already-open Python data, the Tolteca adapter extracts normalized headers,
LO, and channel information and calls the Python indexer. When reduction is
requested, it materializes only the needed I/Q arrays and calls its NumPy reducer. Lazy
Dask/NetCDF data is not automatically a borrowed RAM buffer; materialization
must be visible and timed. No temporary file or subprocess is needed for an
in-process call.

No binding is required for the default Python implementation. If a native
binding is added later, nanobind remains an option for numerical and additional
C++ model/fitter APIs, exposing
arrays and their result/option types. Its [array interface](https://nanobind.readthedocs.io/en/latest/ndarray.html)
supports borrowed CPU buffers and explicit owners for returned arrays. Keep
input owners alive throughout native work and prohibit concurrent mutation;
returned views must keep their native owner alive. Validate dtype/layout and
reject implicit conversions when the caller requests no copies. Release the
GIL during native computation and reacquire it before Python result wrapping,
using the documented [function binding mechanisms](https://nanobind.readthedocs.io/en/latest/functions.html).

Use contiguous/inner-contiguous Eigen views for the common case, with explicit
packing or a supported strided path for others. Arbitrary-stride zero-copy
access is not automatically fastest: nanobind documents that fully dynamic
Eigen strides can disable vectorization, and that dtype conversion can copy
inputs. See its [Eigen interoperability guidance](https://nanobind.readthedocs.io/en/latest/eigen.html).
Support recorded int32 samples with float64 accumulation as well as existing
float64 buffers; do not require an entire raw sweep to be converted merely
to cross the binding boundary.

Keep critical templates/CRTP for model, scalar, and sweep/timestream kernel
specialization. Dispatch once per batch at the binding/CLI boundary. Block
records and workflow options need straightforward value types. Retain GrPPI
in the surrounding C++ execution driver, with an explicit thread budget; the acquisition
baseline starts with one numerical worker per process.

## Keeping semantics synchronized

1. **Two idiomatic implementations:** `SweepReducer` wraps the isolated NumPy
   functions; Kidscpp uses Eigen reductions. Each side uses one index/plan
   implementation internally. No generic arithmetic framework or automatic
   switching between implementations is needed.
2. **One scientific contract:** define grouping, uncertainty, validation and
   selection behavior, then test the defaults and effective options on both
   sides. Record implementation revision and contract version separately.
3. **Independent expected cases and differential checks:** verify both cores,
   native CLI and Tolteca views against analytic and recorded fixtures.
   Compare intermediate indices/plans before comparing numerical results.
4. **Superbuild release gate:** run the production installed implementations
   together, record the compatible Kidscpp/Tolteca revision pair and fail on
   unsupported contracts or absent required backends. Cache identity includes
   source/selection/options and contract version.

Use exact comparison for discrete identities, block/probe bounds, acquired
counts, masks, and ordering. Define justified numerical tolerances for means,
uncertainties and derived frequency arithmetic across builds; require matching
invalid-result and fit-acceptance classification as well. Do not make universal
bitwise equality a promise across compilers or parallel reduction orders.

The existing Python axis tests already cover real tune/sweep files, unit
conversion, partial final steps, channel selection, detached block offsets,
and persistence. Carry those contracts forward and add analytic cases for
repeated frequencies, incompatible header/block counts, empty inputs,
descending scans under the selected policy, nonfinite LO, and interior changes
missed by endpoint sampling. Include pointer/lifetime/layout checks for the
binding and native/Python product round trips. The 13-file numerical benchmark
is useful evidence but does not cover this entire indexing contract.

## Implementation order

First freeze the supported indexing/grouping contracts using the existing
fixtures and known edge cases. Extract NumPy indexing/planning/reduction from
the Python views while preserving their public APIs and diagnostic integration.
Implement the corresponding native stages using Eigen and the existing
scientific stack; the prototype's equal-step constraint and narrow metadata
handling are not the production specification. Add the conformance harness
against these production entry points and wire it into the superbuild.
Finally connect raw and already-reduced inputs to fitting and benchmark
through required acceptance and output handoff. A binding is optional.
