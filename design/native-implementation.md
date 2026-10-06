# Native reduction implementation and Python handoff

Working-tree implementation, October 6, 2026, on `v3.x` after the Spack merge.
This implements native sweep preparation, nonlinear fitting and timestream solving.
See [fitting.md](fitting.md) for the current fitting contract. The optional
[Python interface](../python/README.md) now binds these production targets and
provides an installed-consumer gate against Tolteca. Python extraction and full
contract coverage remain separate work; the gate documents its tested scope.

For Python implementation matching, start with the normative
[cross-language behavior specification](cross-language-conformance.md) and its
shared fixtures. That specification consolidates the current acquisition rules;
dated audit/validation sections below retain the history of earlier revisions.

## Boundaries

| Installed target | Responsibility | Numerical/runtime dependencies |
| --- | --- | --- |
| `kids::reduce` | Block/axis tables, SweepReduce, model parameters and inverse solve | C++23 and Eigen >=3.4 |
| `kids::fitting` | Per-channel model fitting and diagnostics | Reduction, Tula fitting, Ceres >=2.2 |
| `kids::io` | TolTEC NetCDF, model-parameter ECSV, versioned products | Reduction, NetCDF C, Tula ECSV/YAML |
| `kids::workflow` | File processing and GrPPI chunk scheduling | I/O, fitting, Tula GrPPI and logging |
| `kids::kids` | Existing `KidsData`/solver/PSD integration | Existing Tula components plus the new core and I/O |
| `kidscpp` executable | CLI11 options and strict YAML configuration | Workflow, CLI11 >=2.4 |

The installed package accepts `COMPONENTS reduce` without discovering Tula,
NetCDF, GrPPI, or a fitter. All installed components use C++23. The ordinary full
build still uses the existing Tula package closure; removing incidental Ceres
discovery from that closure requires a separate Tula packaging change. No
dependencies are vendored or automatically downloaded at configure time.

Model/CRTP/data-kind machinery and the optional Welch implementation remain.
The new concrete records describe the supported science instead of reproducing
the removed finder hierarchy. Eigen owns arithmetic, reduction, broadcasting
and expression evaluation; there is no replacement generic arithmetic layer.

## Processing steps and migration

The canonical workflow is `BlockIdentify → SweepReduce/TimestreamReduce →
DataProdOutput`. `ToltecAcquisition(path)` owns an opened NetCDF file and exposes
metadata. `BlockIdentify(config)(acquisition)` explicitly reads coordinates and
returns `BlockIndex`, with tables and their completion/coverage/packet status.
It reads no detector I/Q. `acquisition.read_block(index, block, channels)` returns
owned `BlockData`: the original index, selected identities, sample bounds and
matching raw I/Q/time. `read_blocks` supports explicit multi-block selection.
`SweepReduce{}(raw)` follows those identified probes and returns `ReducedSweep`.
Its numerical interface accepts `BlockView`; owned `BlockData` forwards through
that view. Python can construct `BlockView` from compatible resident arrays,
retaining their owners without copying I/Q. Coordinates and selection remain
bound to the samples; the reduction algorithm is shared with the owning path.
`SweepFitter` produces `SweepFitResult.model_params`; `TimeStreamSolver` owns
aligned model rows and reusable coefficients. `TimestreamReduce(config)(raw,
solver)` validates data kind and channel order, then uses GrPPI chunk execution.
`DataProdOutput` publishes ECSV/NetCDF products using the index's own status.

`SweepInput` contains standalone input selection shared by `SweepConfig` and
`FitConfig`; `SolveConfig` describes timestream processing. These plain records
configure file processing, with separate output paths. The CLI/YAML schema is
`kids.reduce/1`. Reducer constructors configure behavior; block/channel selection
belongs to the data passed to the call. There is no `SweepReduceConfig` because
sweep means and population scatter have no optional policy. The array-level
`solve_into`/`solve_timestream` functions remain available for resident data.
`SweepView` and `TimestreamView` retain their small `S21View<Derived>` CRTP mixin.

The CMake numerical component is now `reduce`, exported as `kids::reduce`.
The optional `kids::workflow` target supplies file processing and GrPPI operations,
all in the `kids::reduce` API namespace. Legacy Citlali headers and `kids::kids`
remain available. CLI `--model_params*` and YAML `model_params` are canonical;
old `--calibration*` and YAML `calibration` are accepted input aliases. Supplying
both YAML forms is an error. Existing serialized NetCDF names, flag bits and
`kids.reduction/1` remain unchanged.

## Scientific contract: `kids.reduction/1`

Public data declarations are under `include/kids/data/`; operations are under
`include/kids/reduce/`, and model schemas/equations under `include/kids/model/`.
The numerical kernels do not open files, import workflow configuration, discover
model-parameter files, or own a scheduler. All numerical matrices are float64. The native
owning matrices are row major, with sample/bin first and channel second.

1. `index_sweep(lo_hz, options, explicit_blocks)` groups exactly equal adjacent
   LO values into probes. There is **no tolerance-based clustering**. Each
   negative LO jump starts a new block when `split_resets=true`. Explicit block
   spans override this heuristic and must partition the entire acquisition.
   Nonfinite/nonpositive LO and negative origins are errors. Empty acquisitions
   have no blocks or probes. All sample spans are absolute and half open;
   `sample_origin` permits indexing a caller-provided subarray without losing
   acquisition coordinates. Block and within-block step IDs are zero based.
2. `read_block`/`read_blocks` selects blocks and channels before reduction.
   Empty selections mean all supplied blocks/channels; standalone processing
   retains the latest-completed-sweep default. Block selections must follow
   acquisition order; channel selections preserve caller order. BlockIdentify's
   probe intervals and order are final, including revisited frequencies.
3. `SweepReduce{}(block_data)` returns one `(probe, selected channel)` row per
   identified dwell, with legacy serialized dimension name `bin`. The data must
   cover every selected probe completely. Frequency comes directly from
   `chan_axis.f_chan + probe_axis.f_sweep`, equivalent to `(tone + center) +
   (lo - center)`. Callers never reconstruct a tone matrix. Means and two-pass
   population standard deviations use Eigen reductions (`ddof=0`); NaN/Inf
   propagate normally. Finite I and Q counts are separate; `acquired` counts
   all samples. Both standard-deviation matrices are always present.
4. `TimeStreamSolver(model_params, channels)` aligns by identity and owns
   immutable copies of selected model fields and precomputed coefficients.
   Parameters are named `fp,Qr,Qc,fr,A,normI,normQ,slopeI,slopeQ,interceptI,interceptQ`.
   `f_in_hz` is the calibration evaluation frequency; do not replace it with
   tone+LO. Every requested channel retains its slot, including failed fits.
   Per-channel `calibration_flags` distinguish a nonphysical model (bit 1:
   nonfinite fields, nonpositive frequencies/Qr/Qc, or invalid gain) from an
   unusable inverse (bit 2: nonfinite coefficients, zero gain or zero Qc).
   Negative Qr alone does not prevent the inverse: Qr is not one of its operands.
   Optional recorded `f_out` and opaque source `flag` values are preserved as
   `f_out` and `fit_flag`; fit flags never implicitly select or sort channels.
   Extra unselected rows may be present, but missing/duplicate identities and
   malformed schemas remain errors. The acquisition default uses all input
   tone columns in their original order, irrespective of fit flags or tone mask.
5. `solve_into`/`solve_timestream` use `iq_cal = iq_raw / normalization` with a
   positive finite scalar divisor. The core applies **no observation-number or
   master-mode heuristics**. If `z = (iq_cal - intercept - (f_in-fp)*slope)/gain`,
   then `r + i*x = (1 + i*A)/(2*Qc*z)`. The implementation uses staged Eigen
   real-valued expressions. Output flags are bitwise: 1 nonfinite input,
   2 zero denominator, 4 nonfinite denominator/output, 8 unusable calibration.
   Any sample flag makes both x and
   r NaN. Thus zero response normally has flag 6. Empty sample arrays are valid.
   Inputs/output/workspace must not overlap; the workspace can be reused.

Normalization derived from accumulation lengths uses floating-point division.
The CLI requires calibration accumulation metadata, `--model_params_accumlen`,
or `--normalization`. Historical header models commonly require the caller to
specify 524288; that number is **not** a native default. Historical already-scaled
observations require the caller to supply the applicable divisor explicitly.
One solver is valid for one channel configuration; each call supplies its scalar
normalization. Split changing configurations/calibrations into separate reductions;
per-channel normalization and mixed-source provenance are not implemented yet.

## Eigen indexing and columnar axes

Use `Eigen::Index` for channel identities, sample/block/probe indices, selections,
numerical counts and Eigen dimensions. `kids::reduce::Index` is only a using-declaration
of that exact Eigen type. There are no `ChannelId`/`SampleIndex` wrapper types or
parallel integer policies. NetCDF/ECSV indices are explicitly **int64 on disk**;
that wire format does not dictate Eigen's in-memory index configuration. Readers
check array sizes and integer parsing at the boundary.

This follows the Eigen 5 documentation for [indexing](https://libeigen.gitlab.io/eigen/docs-5.0/group__TutorialSlicingIndexing.html),
[function arguments and Ref](https://libeigen.gitlab.io/eigen/docs-5.0/TopicFunctionTakingEigenTypes.html),
and [storage order](https://libeigen.gitlab.io/eigen/docs-5.0/group__TopicStorageOrders.html).
I/Q matrices remain row major to match sample-by-channel NetCDF slabs. Each axis
column is a contiguous Eigen array, with its natural scalar type. The code uses
public Eigen APIs, `Ref` for numerical views and Eigen's native reductions;
there is no generic replacement for `.mean()` or an additional arithmetic DSL.

`BlockIndex` owns `block_table`, `chan_axis`, and `probe_axis`. These are
columnar value types, with inexpensive row-value accessors for indexing logic.
There is no duplicated row store. The `columns(visitor)` interface supplies the
same names, scalar types and units to both serializers. It is a small schema
adapter, not a second dataframe implementation.

The reference is the Python `ToltecBlocksSchema`, `ToltecAxisSchema`,
`ToltecKidsIOSchema`, and the associated metadata in `tolteca_datamodels/toltec`.
Persisted columns follow the Python table order as well as their names:

| Table / row dimension | Columns |
| --- | --- |
| `block_table` / `block` | `data_kind`, `sample_start`, `sample_end`, `chan_start`, `chan_end`, `probe_start`, `probe_end`, `block` |
| `chan_axis` / `chan_entry` | `block`, `chan`, `f_tone`, `f_chan`, `tone_mask`, `tone_amp`, `tone_phase` |
| `probe_axis` / `probe` | `block`, `step`, `f_lo`, `f_sweep`, `n_samples`, `sample_start`, `sample_end` |

All bounds are half open. Channel/probe bounds index rows of the shared tables.
`chan` retains the original tone-column identity **within each block**; repeated
channel identities in different blocks are expected. `data_kind` uses the Python
`ToltecDataKind` raw bit values: VNA=1, target=2, tune=4, timestream=8. Numerical
`index_sweep` alone leaves data_kind=0 and the channel table empty; the file
reader supplies observation kind and tone properties without detecting blocks again.

`f_tone` is baseband Hz, `f_chan = f_tone + f_lo_center`, `f_lo` is recorded LO
Hz, and `f_sweep = f_lo - f_lo_center`. `tone_phase` is in radians (input `rad`,
`radian`, `deg` and `degree` are supported). Missing mask/phase default to true/zero,
matching Python. Missing amplitude is NaN, with `missing_tone_fields` provenance;
it is never fabricated as unit gain. This is a deliberate extension beyond the
current Python raw mapper, which requires ToneAmp. The native reader requires a
raw acquisition with an LO center; it does not implement Python's processed-file
profile with absent frequency columns.

NetCDF products embed these exact tables as `blocks/index`, `blocks/chan` and
`blocks/probe`. The root numerical channel coordinate is `chan`. Tables describe
the **full input acquisition** (`axis_scope=input_acquisition`), even when the
numerical output selects/reorders channels or blocks, or takes a sample slice.
This keeps bin-to-probe references and absolute sample coordinates stable.
These groups match the mapper's table schema, not its entire detached DataTree
persistence protocol or Pydantic JSON envelope.

Metadata uses `roach`, `nw`, `array`, `array_name`, `obsnum`, `subobsnum`, `scannum`,
`obs_type_code`, `master_code`, `cal_roach`, `cal_obsnum`, `cal_subobsnum`,
`cal_scannum`, `f_lo_center`, `f_smp`, `n_times`, `n_chans` and `n_blocks` where
available. Frequency metadata uses canonical Hz and an explicit `units` mapping.
ECSV adds `axis_schema=kids.axes/1` and `row_dimension`; no Python objects are
serialized into metadata. Observation integers are validated before conversion.

Tula provides the ECSV datatype/header emitter, header parser, YAML support,
logging/timing and GrPPI integration. Tula's typed `ECSVTable` is exercised in
round-trip tests for finite/NaN columns, integer identities and boolean masks.
The companion Tula change in `include/tula/ecsv/table.h` fixes NaN/Inf, Astropy
boolean spellings, full string cells and checked integer/numeric conversion;
malformed cells now fail with row/column context instead of yielding an unchecked
value. Rebuild/deploy Tula from this workspace alongside Kidscpp to obtain that
reader fix. Calibration ingestion keeps its stricter finite-model validation.
No new third-party dependency is introduced.


Timestream indexing currently scans the complete LO vector, so interior changes
cannot be hidden by equal endpoints. This costs an additional O(n_samples) LO
read/allocation; detector I/Q remains chunked. A chunked LO indexer is a future
optimization. Header tone blocks are separate from calibration blocks: a
multiblock timestream tone header requires `--tone_block` (YAML `tone_block`).
Sweep headers must provide at least one slot per detected/explicit block;
unused reserved slots do not count as acquired blocks.

## CLI and formats

```sh
kidscpp solve timestream.nc -o solved.nc --model_params header \
  --model_params_accumlen 524288 --execution seq --chunk_samples 4096
kidscpp solve timestream.nc -o solved.nc --model_params models.ecsv \
  --channels 5,2,9 --execution thr --threads 2 --chunk_samples 4096
kidscpp sweep tune.nc -o reduced.nc --block_output blocks.ecsv \
  --chan_output chans.ecsv --probe_output probes.ecsv
kidscpp run reduce.yaml
```

The `fit` command is specified in [fitting.md](fitting.md). Sequential execution defaults to one thread per
process. `thr` and compiled-in `omp` use GrPPI; the numerical core can also be
invoked from existing GrPPI patterns. NetCDF calls occur serially; only numerical
chunks run in parallel. A file solve loads at most `chunk_samples * threads`
detector rows per batch, plus outputs, numerical workspace and the LO axis described above. Sweep preparation currently
loads the contiguous sample window covering selected sweep bins. There is no
cross-process daemon or global thread pool.

Example solve configuration (unknown or duplicate keys are errors; paths are relative to
the YAML file, not the launch directory):

```yaml
schema: kids.reduce/1
operation: solve
input: timestream.nc
output: solved.nc
calibration:
  source: ecsv           # or header; then omit path
  path: models.ecsv
  order: chan           # input explicitly enables v2 positional rows
  accumlen: 524288      # optional if the ECSV already supplies it
selection:
  channels: [5, 2, 9]
  samples: [0, 4883]
execution:
  mode: thr
  threads: 2
  chunk_samples: 1024
tables:                  # optional for both solve and sweep
  block: blocks.ecsv
  chan: chans.ecsv
  probe: probes.ecsv
```

For header calibration, optional `block` is required if multiple model blocks
exist. A supplied accumulation length that contradicts metadata is rejected.
An explicit top-level `normalization` bypasses accumulation-ratio inference.

A sweep configuration uses `operation: sweep`, optional `selection: {channels: [...],
blocks: [...]}` (or `all_blocks: true` instead of `blocks`), optional selection
keys `rolling`, `completed_through`, `accept_sweep_heuristic`, and
`sweep_completion_fraction`, and a `sweep` section with `split_resets`,
`probe_output`, and optional `block_ranges: [[0,1770],[1770,3540]]`. Removed
`grouping` and `uncertainty` settings are rejected, as are the former CLI
`--grouping` and `--no-uncertainty` options.
Explicit boundaries partition the entire file. Only the selected blocks are
reduced; the product retains the full acquisition index. The CLI/workflow
default selects the latest completed sweep, using the acquisition controller's
post-block invocation as confirmation that the tail has finished. `--rolling`
withholds that confirmation: a successor closes earlier blocks, while the tail
remains ongoing until the caller confirms an exclusive block boundary with
`--completed_through N`. No completed sweep means no published output.
The block-data API accepts explicit block selections when reading the data.
`--all_blocks` selects all acquired sweeps, including ongoing ones; explicit
`--blocks` likewise overrides automatic completion-based selection.
The declared `NumSweepSteps` and `NumSamplesPerSweepStep` describe nominal coverage:
expected probe count and at least the declared repetitions per probe. Short
coverage generates a warning but does not undo lifecycle completion. The 90%
received/expected-sample heuristic is retained as `likely_complete`, evaluated
per detected block to tolerate distributed losses. `--accept_sweep_heuristic`
allows this estimate to select a rolling tail, labelled with completion source
`sample_coverage_heuristic`. `--sweep_completion_fraction` sets its threshold
(default 0.9). Explicit caller/next-block evidence takes precedence. The heuristic
is useful acquisition policy; it is not a producer commit marker.

Calibration ECSV is a deliberately bounded scalar-numeric profile: space or
comma delimiter, named `f_in` and schema-described model fields, and integer
`chan` (`channel_id` remains an accepted legacy alias). Both names together are
ambiguous and rejected. Scalar float32/float64/int32/int64 numeric columns are supported.
Frequency columns accept absent units (canonical Hz), Hz, kHz, MHz, or GHz.
For gainlintrend, other coefficients use absent/dimensionless units. Unknown models
retain their declared units and parameter count but cannot be numerically solved.
See [the model descriptor contract](fitting.md#fit-01a--model-schema-on-disk);
unversioned legacy inputs alone infer the eleven-parameter v1 profile.
Unsupported compound-unit conversions, serialized/masked columns and malformed
numeric cells fail explicitly. NaN/Inf model cells remain in their channel slots
and are classified during preparation. Optional `flag` must be an integral,
nonnegative uint32 value; `f_out` honors frequency units. Other additional
columns are ignored. Accumulation
metadata may be `accumlen` or `Header.Toltec.AccumLen` in a mapping or ordered map.
Legacy reports without a channel identity column require `--model_params_order input`, matching
**all original input channels** before selection. There is no ASCII fallback.

TolTEC input reads numeric variables through NetCDF with scalar `scale_factor`,
`add_offset`, `_FillValue`, and `missing_value` decoding. Explicit missing values
become NaN before arithmetic. Tones/LO honor supported frequency units. Channel
identity is the original zero-based tone column, never a renumbered selection.
Time values from `Data.Toltec.Ts` (or early `Xs`) are retained as float64 along
with their source-variable name; integer timestamps needing more than float64
precision are outside this profile. Packed unsigned reinterpretation and
multi-valued missing-value attributes are outside the supported profile.

Outputs are NetCDF4 with `contract=kids.reduction/1`, input/calibration source,
model parameters, normalization, original channel IDs and sample indices. Sweep
outputs include means/stddev, finite/acquired counts, frequencies, the full
block/channel/probe tables and explicit bin-to-probe membership. The optional
ECSV files contain the same typed columns and canonical units as the NetCDF groups. Products are published
from sibling temporary files with no replacement of existing files. The NetCDF product and
optional axis tables are independently published, not a multi-file transaction.
This new product schema is distinct from the existing Citlali-compatible writer.

CLI diagnostics use Tula/spdlog on stderr with timestamps and process IDs, so
thirteen processes can be distinguished. `kidscpp --log_level debug solve ...`
adds chunk boundaries; `--log_level off` suppresses diagnostics. The stdout
completion summary remains concise. Libraries use the caller's logger without
reconfiguring global logging. File drivers report input, calibration/normalization,
execution settings, table counts, output paths and elapsed time.

## Existing solver migration

`TimeStreamSolver` now adapts to the same reduction kernel, preserves optional
GrPPI/Welch diagnostics, and owns serialization context instead of borrowing its
input. Existing model/data-kind specializations remain. Intentional changes:

- `fitreportdir` is an error. The caller supplies `fitreportfile` or header data.
- A requested external file failing validation is an error, without fallback.
- Positional ECSV requires `calibration_order: input`.
- Supply `normalization`, calibration metadata, or `calibration_accumlen`.
  Normalization accepts integer/double values and no longer uses integer division.
- The old reader rejects ambiguous tone/model blocks; use `io::ToltecAcquisition`
  when selecting a block explicitly.
- Solver results own metadata/axes without an I/Q copy; invalid samples have
  flags, and short legacy NetCDF strings are padded safely.

Citlali's caller-side directory search/configuration has **not** been migrated in
this Kidscpp-only change. Its invocation must be updated before deploying this
solver change into acquisition. No source changes were made in Tolteca or Citlali.

## Conformance and validation

The Python session should start with `tests/conformance/v1.yaml` and the contract
above. `test_conformance.cpp` consumes that exact fixture through production
functions. Preserve exact IDs, bounds, membership, counts and flags; compare
float64 numerical results with stated tolerances. Preserve NaN locations rather
than treating any pair of failed reductions as a success. Extend independently
calculated error/edge cases alongside both implementations. The future superbuild
gate must exercise installed production implementations, not benchmark kernels.

Validated locally using LLVM 20.1.8, Eigen 3.4.0, CLI11 2.7.2 and the existing
Spack NetCDF/Tula dependencies on macOS arm64:

- 21 CTest cases: core, legacy adapter, file workflows, strict YAML, GrPPI
  seq/thr/omp, ECSV identity, packed input, empty/incomplete output and fixtures.
- Separate installed full-library and reduction-only consumers; the latter
  asserts no Tula or NetCDF discovery.
- The installed CLI runs both real-data jobs with its installed runtime library
  paths. Thirteen simultaneous standalone solves of the same real timestream
  fixture all completed and produced identical x/r/flag/axis arrays. This is a
  concurrency correctness check, not a thirteen-ROACH latency benchmark.
- AddressSanitizer and UndefinedBehaviorSanitizer on the same 19 cases using
  Apple Clang 21. The local upstream LLVM 20 ASan runtime hung even for an empty
  `main`; the Apple run used a local compiler launcher to translate the installed
  Tula package's `-fopenmp` flag into Apple's `-Xpreprocessor -fopenmp` spelling.
  Dependencies themselves were not rebuilt with instrumentation.
- `tests/validate_real_data.py`: 6,377,198 timestream values checked against an
  independent complex inverse (maximum absolute difference 6.94e-18), and
  1,118,640 sweep mean/stddev/frequency values against NumPy (2 blocks, 354 bins).
  The script is optional and does not import or modify Tolteca.

Real inputs were observation 011367's 2020 timestream and observation 145609's
2025 tune. These checks establish numerical correctness on these fixtures;
they are not acquisition-deployment certification or a new performance claim.
The earlier 13-process benchmarks remain background evidence. Re-run latency,
memory and contention measurements on the final deployed build before selecting
its production thread/chunk settings.

The axis revision additionally checks the real 2025 two-block tune against the
existing Python mapper: 2 block rows, 1,264 channel rows and 354 probe rows,
including column order, dtypes, units, metadata and NetCDF/ECSV values, while
numerical channel/block selection is reordered. Run the optional read-only gate:

```sh
python tests/validate_axes.py /path/to/kidscpp /path/to/tune.nc
```

`tests/eigen_core` independently builds the production core and scientific tests
against a chosen `Eigen3_DIR`, without mixing Eigen versions within the installed
Tula/Ceres dependency closure. Eigen 5.0.1 passes this gate; the full application
continues to use the resolved Spack Eigen 3.4.0 closure until that closure is
upgraded coherently. Both release and Apple Clang ASan/UBSan builds pass the full
suite. No Python implementation was changed.

The companion Tula fix passes all four focused ECSV checks, including real tune
reports. The broader Tula test build hits an existing Spack NetCDF-C++ export
issue (`netcdf.h` is not propagated to Tula's standalone NetCDF test). That
packaging issue is outside the parser fix; Kidscpp explicitly links NetCDF C and
its full test suite and installed consumers are checked separately.

## Legacy executable comparison — initial 2026-10-05 baseline

This subsection records the comparison before the acquisition-policy correction
below. Its strict bad-row rejection and all-block default are superseded; the
original logs remain useful evidence of what exposed those problems.

The numerical reduction agrees with the actual legacy executable on the tested
reference data, when calibration, channel selection and sweep block selection
are aligned. This is not complete behavioral or file-format compatibility.

The executable in the older checkout is `build/bin/kids`, not
`build/bin/kidscpp`. Its embedded version is
`789f10c-dirty (2024-10-22T09:55:23)`, while that checkout's current source HEAD
is `4a3428e`; source HEAD alone does not identify the tested binary. The installed
v3 executable reports `3.1.0`. SHA-256 fingerprints of both binaries and every
input, full commands, exit statuses and log paths are retained in
`build-native/legacy-regression-20261005/report.json`. All generated products and
logs are beneath that ignored build directory. Neither original reference data
nor the older checkout was modified.

| Comparison | Coverage | Result |
| --- | --- | --- |
| Sweep mean I/Q and frequency | 14 files; 4,794,936 values | Exactly equal for the corresponding block |
| Header-calibrated 2020 timestream | 4,883 samples × 653 channels; 6,377,198 x/r values | Maximum absolute difference 8.14e-20 |
| 2025 timestream with the same explicit legacy fit report | 7,756 samples × 629 selected channels; 9,757,048 x/r values | Maximum absolute difference 8.14e-20 |
| Same 2025 input, sliced/chunked/reordered | Samples `[37,5000)`, 629 channels in reverse order; 6,243,454 x/r values | Maximum absolute difference 8.14e-20 |

All 54 compared arrays passed. Every compared value was finite; the successful
v3 timestream products had no sample flags. Timestamps and evaluation frequencies
matched exactly in all three numerical timestream comparisons. The x/r tolerance
was `rtol=1e-12, atol=1e-15`; the observed maximum was
`8.131516293641283e-20`. Sweep, timestamp and frequency comparisons required exact
equality. Header and external-calibration cases exercised normalization factors
1 and 4 respectively. The sliced case used 1,024-sample chunks and v3's GrPPI
thread execution with two threads, versus sequential legacy processing.

The sweep set includes a single-block 2023 target sweep (observation 110246), a
VNA sweep (110245), all 11 available ROACH tune files for 110248, and the 2025
tune paired with timestream 131289. The reference set contains no ROACH 5 or 10
file for that 2023 tune; this is not coverage of all 13 ROACHs. The 2023 and 2025
tunes each contain two blocks. Legacy processing keeps only the last block;
v3 retains both by default. The check compares legacy data with the corresponding
last v3 block and also verifies that detected dwell counts match the legacy
header repetition count. The additional first blocks in these files are not
validated by the old binary; multi-block reduction has separate independent
NumPy coverage on observation 145609, described above.

Four observed behavior differences are checked separately from numerical
agreement:

- The original 2020 timestream (011367) makes the legacy output writer abort
  because attenuation metadata is absent. v3 writes it successfully. For the
  numerical comparison, **both executables received the same copy** with only
  missing scalar `Header.Toltec.SenseAtten` and `Header.Toltec.DriveAtten` added as
  zero. Every original variable value was verified unchanged. These placeholders
  permit the legacy writer to run; they are not measured attenuation values.
- The original 2024 (018230) and 2025 (131289) timestream headers contain zero
  `normI`/`normQ` and `Qc`. The old binary exits successfully with all-NaN x/r;
  v3 exits with an invalid-calibration error. Neither is counted as a numerical
  pass.
- The old fitter's 633-row report for the paired 2025 tune includes negative
  `Qr` in channels 86, 133, 158 and 398. Legacy solving produces finite output
  even for those rows, while v3 rejects the unfiltered input at channel 86.
  The caller explicitly selects the remaining 629 rows for the numerical
  comparison; neither the fit report nor raw samples are rewritten. Selection
  checks finite model parameters, positive model frequencies/`Qr`/`Qc`, and
  nonzero gain. This is not a cut on fit-quality flags.

This baseline exposed that rejecting an entire solve for one bad row was
inappropriate for acquisition. The correction below preserves every channel;
the original selected-channel check is now only additional API coverage.

The legacy CLI also performs fitting (and VNA finding) while producing its
processed sweeps. Here the comparison covers the resulting mean I/Q and frequency
arrays and uses its fit parameters as common solver input. It does **not** establish
equivalence of fitting, finding, uncertainties, PSD diagnostics or serialized
product schemas. This historical check predates the fitting operation; see
[fitting.md](fitting.md) for the current v1 parity audit. Recorded wall times
are diagnostic only: these commands perform different amounts of work, so they
are not a performance benchmark. Fractional accumulation ratios and the legacy
early-observation normalization override were not exercised by these fixtures.

Reproduce with Python containing NumPy, Astropy and netCDF4 (Python 3.11 or later),
using a fresh output directory:

```sh
python tests/compare_legacy.py \
  --legacy /Users/ma/Codes/toltec/toltec_astro/kidscpp/build/bin/kids \
  --native build-native/install/bin/kidscpp \
  --reference ../tolteca_test_data/data_lmt/toltec \
  --output build-native/legacy-regression-new
```

Header-calibrated legacy runs receive an empty fit-report directory to prevent
accidental discovery of a different calibration. External-calibration runs
receive the exact same ECSV path in both tools. The harness fails on missing
cases/arrays, failed numerical runs, nonfinite comparison results, numerical
mismatches, and departures from the documented error outcomes. It records
expected legacy/v3 behavior differences separately from unexpected failures.

## Acquisition policy correction and v1 source audit — 2026-10-05

The acquisition contract is one output channel per input tone, in input order.
Failed fits are data with flags, not instructions to drop rows or abort other
channels. The updated solver follows this contract. Explicit `--channels` remains
an optional low-level selection, never an automatic fit-quality filter.

Source evidence from the v1 checkout and the available acquisition writer:

- `src/kids/sweep/fitter.cpp:411` constructs `output(ntones, ...)` with `f_out`,
  `f_in`, `flag`, and the model fields. It does not sort or discard fit rows.
  For `OutOfRange | LargeOffset` it sets `f_out = f_in`; other nonzero flags do
  not universally trigger this fallback. `include/kids/sweep/fitter.h:68`
  declares the v1 bit definitions. Source flags are therefore retained verbatim;
  the new inverse does not reinterpret every nonzero flag as unusable.
- `src/kids/toltec/ncfile.cpp:378` chooses sweep/header slot 1 only when the
  acquired sample count represents more than 1.9 nominal sweeps, otherwise
  slot 0. The same slot supplies `ToneFreq` and `ModelParams`. Its segment code
  at line 447 uses nominal repetition counts and modulo arithmetic. This is a
  legacy partial-data heuristic. V3 retains the useful 90% tolerance per detected
  block, without copying the two-block whole-file arithmetic or modulo slicing.
- `../tlaloc/src/ToltecRoachWriterNetcdf.cc:317` reserves two header slots for a
  tune and initially writes the current tones and model parameters into both.
  `exec_update()` at line 606 replaces slot 1 from the updated ROACH state.
  `TargSweepObsNum` is observation-level metadata written at file creation.
  It must not be treated as proof that every block has the same model provenance.

The intended causal sequence is:

| Acquired block | Header model records | Result of reducing/fitting this block |
| --- | --- | --- |
| First sweep (0) | Model already loaded from the preceding calibration observation | Intermediate tune table used to refine/upload the second probe set |
| Second sweep (1) | First sweep's fitted model after upload | Final tune table for subsequent acquisition |

In particular, slot 1 is not the final fit to sweep 1 itself. Recorded header
parameters and newly computed fit results are distinct objects; reading a
header must not silently replace the measured tone axis with its `f_in` or
`f_out`, or claim that reading the header performed a new fit. The native
`header_calibration(block)` reads exactly the requested slot and now preserves
its optional `f_out` and `flag`. The full first-block header in reference tune
131289 differs from its current tone configuration; the second slot's `f_out`
is within 244.140625 Hz of its tones. These observations are consistent with
incoming model history, but do not prove every historical header was populated
correctly.

The CLI/workflow defaults to the latest completed sweep, with the caller's
post-block invocation providing completion evidence (see the rolling contract
below). Future reserved header slots may be present without acquired data and
are not interpreted as completed blocks. Low-level multi-block
reduction and full acquisition axis exports remain available. At this audit
stage the CLI did not yet publish a fresh fit. The subsequent native fitter
integration is now specified in [fitting.md](fitting.md).

Validation after the correction:

- 25 release tests and the same 25 Apple Clang ASan/UBSan tests pass, including
  first-complete/second-partial/second-complete snapshots, uninitialized future
  tone slots, source model-slot/flag retention, and threaded bad-row solving.
- The five independent core tests also pass with Eigen 5.0.1.
- `tests/compare_legacy.py` now requires all-channel solving and flag preservation
  as the acquisition gate. The 14 original sweep files plus a copied first-sweep
  prefix match the old binary exactly: 5,131,059 I/Q/frequency values. All 61
  numerical arrays pass; 32,196,796 finite x/r values differ by at most
  8.131516293641283e-20. This includes **all 633 channels** in observation 131289,
  with all source fit flags preserved and its four negative-Qr channels marked
  `nonphysical_model`, while retaining computable x/r.
- The 2024 and 2025 zero-gain headers now complete with all original 649/633
  channels and NaN x/r carrying `invalid_calibration`. They are explicit bad-model
  behavior checks, not all-NaN numerical passes.

The new run's executable/input fingerprints, commands, logs and measurements are
in `build-native/legacy-acquisition-20261005/report.json`. The earlier
`legacy-regression-20261005` output is the superseded baseline, not evidence for
the current flags or default-selection policy. Neither raw reference files nor
the v1/Tlaloc/Python sources were changed.

## Rolling acquisition status and the Tlaloc contract — 2026-10-05

The count-based completion rule in the initial acquisition audit is superseded.
Lifecycle completion, sample coverage, and allocated header capacity are separate
properties. The source of acquisition truth is the current Tlaloc checkout:

- `../tlaloc/src/ToltecRoachManager.cc:2330` runs first sweep, synchronous
  reduction, tone loading, `exec_update()`, second sweep, synchronous reduction,
  then file close. `reduce_do()` at line 1202 invokes the reducer according to
  that plan. Both normal reduction invocations see a finished tail block even
  though the NetCDF file remains open.
- `../tlaloc/src/ToltecRoachWriterNetcdf.cc:25` creates a classic NetCDF file;
  line 32 declares the unlimited `time` dimension. `numSweeps` and tone/model
  arrays are preallocated. Both tune slots are initially populated from current
  state, and `exec_update()` at line 606 replaces slot 1. Neither allocated size
  nor nonempty header values establish acquired or completed block counts.
- The writer's `Data.Toltec.SampleType` declaration at line 249 describes
  0 = timestream, 1 = sweep, 2 = second target sweep. `targ_sweep()` at manager
  lines 1441–1453 reuses the tune file and increments the type for sweep two.
  The 2023/2025 reference tunes instead contain type 1 throughout, so LO-reset
  detection remains a compatibility fallback. LO changes within a timestream
  create probes, not new acquisition blocks.
- `save_sweep_packet()` at manager line 1345 does not propagate the save timeout
  as a failed block; the UDP save path at `ToltecRoachUdp.cc:619` waits for the
  requested sample count or a timeout. A controller-finished block can therefore
  have fewer acquired samples than nominal. Missing samples affect data quality,
  not whether acquisition has moved on.
- `ToltecRoachWriterNetcdf.cc:540` writes I/Q, LO, sample type, timestamps, then
  increments its in-memory count and calls `sync()`. It writes no explicit
  per-block completion record or committed-record watermark. `exec_close()` at
  line 499 updates observation end time; this is not the first sweep's completion
  signal, and the initially written end time is not such a signal either.

`inspect_acquisition()` is an Eigen-only API over an `BlockIndex` with any
number or kind of blocks. It reports each block's completion source, the latest
completed and ongoing block/probe, and the exclusive completed sample boundary.
A successor block closes its predecessor. The tail stays unconfirmed unless
`CompletionEvidence` supplies `last_block_complete`, `completed_through`, or
`accept_sweep_heuristic` when that block meets the coverage estimate.
The latter must be an observed block boundary, not an arbitrary interior record
or a future position. Earlier probes within an ongoing block can be complete;
the tail probe remains ongoing. Optional per-block `SweepExpectation` values
produce independent coverage diagnostics; accepting the estimate records inferred
completion explicitly instead of presenting it as caller confirmation.

`ToltecAcquisition::sample_index()` reads only the record coordinates needed for block
and probe detection. It does not read tone/model payloads, so empty files and
many mixed blocks can be inspected even when the reserved tone slots are empty
or fewer than the block count. The adapter recognizes the current writer's three
sample types, maps them into the shared `data_kind` vocabulary, and rejects
unknown/unwritten values. Same-type sweeps can use the LO-reset fallback.
Explicit block ranges handle otherwise ambiguous boundaries in the library API;
there is no general way to infer two same-kind, same-LO blocks from these legacy
records alone. Full channel-axis projection still follows the legacy header-slot
layout. Supporting arbitrary future mixed-block reductions additionally requires
an explicit mapping from each block to its tone/calibration configuration.

The workflow entry point is `BlockIdentify(config)(acquisition)`, returning
`BlockIndex` with `.status`. `BlockIdentifyConfig` combines indexing options,
explicit block ranges/tone selection, completion evidence and
`include_channel_axis`. Its status-only mode reads neither tone/model payloads
nor detector I/Q. The lower-level coordinate and status methods remain available.

```cpp
kids::io::ToltecAcquisition acquisition(path);
const auto index = kids::reduce::BlockIdentify(
    {.completion = {.last_block_complete = true}})(acquisition);
const auto block = index.status.last_complete_block.value();
const auto raw = acquisition.read_block(index, block);
const auto sweep = kids::reduce::SweepReduce{}(raw);
```

The opened acquisition freezes its observed record extent. `refresh()` reopens
it; identify again before reading further data. Process-local generation checks
reject an index from another handle or an earlier refresh, even with unchanged
path and extent. Already returned indexes and raw/reduced data remain owned,
valid records of the earlier observation. Raw `read(range)` remains available
for specialized array callers, but does not attach axes. Full input axis tables
survive block/channel selection. See [the block-data API](block-data-api.md).

```console
# Inspect a rolling snapshot; an unconfirmed last block stays ongoing.
kidscpp status tune.nc
# The controller confirms the currently observed tail has finished.
kidscpp status tune.nc --last_block_complete
# Existing acquisition subprocess behavior: reduce the finished last sweep.
kidscpp sweep tune.nc -o after-sweep.nc
# During acquisition, reduce the latest confirmed/preceded sweep only.
kidscpp sweep tune.nc -o rolling.nc --rolling
# A controller can supply a specific exclusive completed block boundary.
kidscpp sweep tune.nc -o confirmed.nc --rolling --completed_through 1770
```

`status` writes a single `kids.acquisition-status/1` YAML document to stdout,
including observed extent, unlimited dimension name, header-slot capacity,
block/probe progress, completion sources and optional coverage. It defaults to
rolling semantics; `sweep` defaults to the existing post-block subprocess
semantics. The equivalent YAML sweep selection is
`selection: {rolling: true, completed_through: 1770}`. Explicit `blocks` or
`all_blocks` can include ongoing sweeps for diagnostics.

This provides status and snapshot reduction primitives, not a transactionally
safe live streaming service. A frozen extent does not guarantee that every
variable in the final record has been committed while another process writes.
Today's post-block controller handshake and producer flush are the usable
synchronization contract. Fully autonomous rolling acquisition should expose a
producer-published committed sample boundary, block ID/type and completion state,
plus block-to-header mapping, published only after the corresponding records and
configuration are flushed. That metadata can use the same single unlimited
record dimension with fixed-capacity header slots; it does not require a second
unlimited dimension. A supervisor can then refresh, process only newly committed
ranges, retain ongoing-probe accumulators, and finalize at confirmed boundaries.
File replacement/truncation must reset that supervisor's state. No Tlaloc writer
change, watcher daemon, or persistent incremental accumulator is part of this
implementation.

Validation of the rolling changes:

- All 29 release tests and the same 29 Apple Clang ASan/UBSan tests pass. New
  coverage includes an empty/growing classic NetCDF file, five mixed blocks,
  unused header slots, frozen record extents, explicit completion boundaries,
  short-but-finished blocks, full-count-but-unconfirmed tails, sample windows,
  and CLI/YAML behavior.
- All seven independent reduction tests pass against Eigen 5.0.1. Both installed
  consumers pass; the reduction-only consumer uses the exported status API
  without discovering Tula or NetCDF.
- The refreshed legacy regression passes all 61 numerical arrays across 15
  sweep cases and seven timestream cases: 5,131,059 sweep values match exactly,
  and 32,196,796 finite x/r values differ by at most 8.131516293641283e-20.
  Commands, binary fingerprints, expected behavior differences, and results are
  in `build-native/legacy-rolling-20261005/report.json`.
- On reference tune 131289, rolling status reports completed block 0 and
  unconfirmed block 1, even though both meet nominal counts. Confirmation at
  sample 3540 closes block 1. Rolling reduction of block 0 exactly matches the
  first-sweep-only snapshot for I/Q, uncertainty, frequencies, channel IDs and
  probe membership. Evidence is in the same run's `rolling-status.json`.

The append test uses deliberate producer flushes between reader operations; it
does not claim safety against a writer interrupted midway through a record.

## Loss-tolerant sweep checks and the 90% heuristic — 2026-10-05

Missing UDP packets remove both the measured I/Q and its recorded frequency.
The reduction therefore uses the received LO coordinate to identify dwells and
constructs frequency/I/Q pairs from those same rows. A short dwell contributes
its actual received samples and population standard deviation; an entirely
missing dwell contributes no invented frequency or I/Q point. Acquired/finite
counts retain the actual sample sizes. `step` is the observed dwell ordinal,
not a claim that all planned steps were acquired. The fitter's irregularly
sampled frequency-vector contract remains the appropriate consumer interface.
Future smoothing/derivative checks must also respect those coordinates; any
optional interpolated diagnostic view must not silently replace the fit inputs.

`SweepCoverage` reports expected/received samples, received fraction, expected
and observed probe counts, short probes, and absent-probe count. Absent-probe
count is the deficit against the nominal count; without an explicit planned LO
grid it does not identify the missing frequencies or distinguish missing from
not-yet-acquired dwells. The historical 90% tolerance is evaluated independently
for each detected block. Thus two sweeps each missing 10% can both qualify, even
though the whole file contains only 1.8 nominal sweeps. A loss in one sweep does
not shift the next sweep's header selection or sample boundaries.

`inspect_packets()` checks uint32 counter continuity within probes. The NetCDF
adapter reads PacketCount from `Data.Toltec.Ts[:, 3]`, preserving the uint32 bits
stored in the writer's signed NC_INT. Tlaloc's UDP recorder writes only while
`doRecord` or `nSaves` is active (`ToltecRoachUdp.cc:460`), and the sweep manager
stops and restarts saves around each LO change. Inter-probe counter jumps are
therefore excluded from inferred packet loss. This is observable on tune 131289:
353 inter-dwell jumps and zero within-dwell gaps before synthetic removal.

Forward counter gaps report skipped packet IDs and their original received-row
and probe positions. Wraparound is handled modulo 2^32; duplicates and backward
steps/reset-or-reorder ambiguity are reported separately. This is a continuity
diagnostic: skipped IDs need not represent permanently lost packets if the
stream is reordered/reset, and the counter alone cannot account for losses at
the leading/trailing edge of a dwell or inside an entirely absent dwell. The
nominal coverage check complements it. Missing counters are reported as unknown,
not zero loss. Received data are never padded, deduplicated, or reordered by
this check.

`status` reports the coverage estimate and packet checks automatically.
`sweep --rolling --accept_sweep_heuristic` accepts the default 90% estimate for
selection; YAML uses `selection: {rolling: true, accept_sweep_heuristic: true}`.
Post-block acquisition invocation still supplies the stronger caller completion
evidence. Every workflow sweep product stores the same status document in its
`acquisition_status` NetCDF attribute, including threshold and evidence source.

`tests/validate_packet_loss.py` copies a real tune and removes one interior
packet from every ten-sample dwell. On observation 131289, that removes 354
records spread across both blocks, all of which the within-probe check detects.
The heuristic selects block 1 at 90% coverage, preserves all 633 channels, and
matches an independent NumPy mean computed with the received LO/I/Q pairs.
The raw reference is unchanged. Run evidence is recorded in
`build-native/packet-loss-20261005/report.json`.

After this correction, all 33 release tests, the same 33 ASan/UBSan tests, all ten
Eigen 5 core tests, and both installed consumers pass. The legacy regression was
rerun against the updated executable: all 61 numerical comparison arrays pass
with no unexpected failures (`build-native/legacy-packet-check-20261005/report.json`).

## Reference-specification conformance audit — 2026-10-05

The implementation was checked against ACQ-01 through ACQ-09 of
[the normative acquisition specification](cross-language-conformance.md).
This audit added six regression tests and the combined `ToltecAcquisition::inspect()`
entry point. The CLI status and sweep workflows now obtain the tables and their
diagnostics together and reuse them for selection and persisted products.

Three new tests first failed on the pre-audit implementation, then passed with
the corrections: unrelated equal-length NetCDF dimensions are rejected;
caller-supplied indexes cannot split adjacent equal LO runs within a block;
and a mixed file cannot use the legacy constant-LO fallback for observed sweep
samples. Invalid probe LO now also has the specified `frequency` error category.
The adapter now applies available sweep-count headers to observed sweeps even
when global ObsType says timestream; pure timestreams still ignore unused counts.

| Requirement | Implementation and acceptance evidence |
| --- | --- |
| ACQ-01: received coordinates, identities, maximal probes | `index_sweep` / `validate_index`; independent fixture bounds, explicit same-LO boundaries, invalid manually supplied probe partition, full tone-row and flag retention tests |
| ACQ-02: raw kinds and block boundaries | Reader coordinate dimension checks; ObsType 0..4 and raw types 0/1/2 mapping, unknown values, same-LO 1→2 transition, explicit overrides and mixed-kind rejection, timestream interior-LO and missing-LO tests |
| ACQ-03: header capacity and provenance | Growing classic file with more blocks than header slots; partial first-sweep snapshot with unused slots; explicit model/tone selection and per-block channel tables |
| ACQ-04: coverage | Distributed 90% loss fixture and real loss injection; short/absent dwell counts, unclipped fraction, mixed-file expectations and unknown timestream coverage |
| ACQ-05: completion and selection | Independent policy fixtures, post-block versus rolling tests, CLI/YAML watermark handling; latest/all sweep selection with a later completed timestream |
| ACQ-06: packet continuity | Probe-local wrap/gap/duplicate/backward fixture, signed raw counters, ignored pauses at LO and same-LO block boundaries; no changes to received rows |
| ACQ-07: received frequency/I/Q pairing | Missing-dwell and reordered-channel fixtures, selected sample windows, sample-weighted means and population uncertainty; legacy and NumPy comparisons |
| ACQ-08: snapshots and products | Empty/growing frozen-extent tests and refresh, full input axes despite numerical selection, Tula ECSV round trip, persisted status/coverage/packet diagnostics |
| ACQ-09: errors and numerical acceptance | Typed error assertions, shared independent YAML expectations, channel/flag/nonfinite-pattern checks, no output for invalid selection |

Verification against the updated source and installed executable:

- **40/40 release tests** and **40/40 Apple Clang ASan/UBSan tests** pass.
  Sanitizer evidence: `build-native/conformance-audit-sanitize-tests.log`.
- **11/11 Eigen 5 core tests** and both installed-package consumers pass.
- **61/61 legacy numerical comparison arrays** pass across 15 sweep cases and
  7 timestream cases, with no unexpected failures. The comparison covers
  5,131,059 sweep values and 32,196,796 finite timestream x/r values, alongside
  independent shape, channel-order and nonfinite-pattern checks. Evidence:
  `build-native/legacy-conformance-audit-20261005/report.json`.
- Real observation 131289 loss injection removes and detects **354 records**,
  accepts the final block at **90%**, preserves **633 channels**, and matches
  independently computed NumPy means and measured frequencies. Evidence:
  `build-native/packet-loss-conformance-audit-20261005/report.json`.

This is native acquisition-profile conformance evidence. Python matching and
the proposed cross-repository gate still belong to the separate Python work.
The combined result does not add writer transactions, a rolling daemon,
persistent accumulators, or arbitrary block-to-header configuration mapping;
the snapshot and legacy-adapter limits in ACQ-03/ACQ-08 remain explicit.
