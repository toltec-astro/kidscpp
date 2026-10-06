# Kidscpp v3 architecture review

Reviewed 2026-10-05 at Kidscpp `02836a5`, with the actual v1.x checkout at
`4a3428e` and the older `refs/kidscpp` snapshot at `5aaf812`.
See the [architecture slides](kidscpp-native-reduction.html) and
[evidence and reproduction](kidscpp-native-reduction-evidence.md).

## Implemented vocabulary refactor — 2026-10-06

The working tree now implements `kids::reduce` and the shared pipeline names:

```text
sweep:      BlockIdentify → SweepReduce      → DataProdOutput
                                      ↘ SweepFitter → fitted ECSV
timestream: BlockIdentify → TimestreamReduce → DataProdOutput
```

`BlockIdentify` is the final name from the current Python discussion; it replaces
both the detached `prepare_kids_data` proposal and the intermediate names
BlockDiscover/BlockExtract. Python creates its working scopes; C++ returns
`BlockIndex` containing tables and their status. Neither opening the acquisition
nor metadata access implicitly runs identification.

`ToltecAcquisition.read_block(index, block, channels)` creates owned `BlockData`
with the original axes, sample range, channel identities and matching I/Q/time.
`BlockView` supplies the same numerical interface over borrowed storage; the
Python wrapper retains array owners without copying compatible I/Q buffers.
`SweepReduce{}(raw)` produces one row per identified probe, with mandatory
population scatter. No grouping or selection policy lives in the reducer.
`ModelParamsTable` replaces `Calibration`; `TimeStreamSolver` owns aligned rows
and reusable coefficients. `SweepFitter` returns `SweepFitResult`.
`SweepConfig`, `FitConfig` and `SolveConfig` are standalone configuration records;
each has explicit output paths. See [the current API](block-data-api.md).

Headers now follow `data/`, `model/`, `reduce/`, `io/`. `SweepView` and
`TimestreamView` use a small CRTP signal mixin independently of acquisition
organization. Scalar-templated Ceres models remain static. GrPPI stays in the
workflow build component; no runtime dispatch library was added. File schemas,
flag bits, the 90% heuristic, tone count/order and numerical conventions remain
unchanged. The legacy Citlali API is a compatibility adapter.

The following assessment records the **pre-refactor** findings at `02836a5`.
Use [native implementation](native-implementation.md) and the current slides for
the implemented API, and the research below for the alternatives considered.

## Assessment

The concern is justified. V3 has useful architectural boundaries, but its public
organization does not consistently express them. The implementation replaced a
small set of recognizable domain objects with many stage records and free
functions, while retaining the old vocabulary for Citlali. Some new types live
in the wrong domain header; build targets, namespaces and paths disagree.
These are concrete sources of obscurity, rather than necessary consequences of
modern C++ or high performance.

The next change should be an API and organization cleanup using the established
KIDs vocabulary, preserving scientific kernels and acquisition semantics. Introducing another general
polymorphism framework first would not address the main problems.

A separately labeled v2 source baseline was not identified in the inspected
checkouts/refs. Historical statements below refer to the actual v1.x checkout
and the older production snapshot, rather than assigning unsupported changes
to a particular v2 release.

## What changed and why

| Area | Earlier design | Current v3 | Benefit and cost |
| --- | --- | --- | --- |
| Domain data | `KidsData<kind>`, CRTP/traits, WCS axes and compound variants | Explicit block/probe/channel tables, index/status, reduction records | Makes the cross-language contract and rolling state visible; increases the number of public names |
| Processing | Callable `SweepFitter` / `TimeStreamSolver`; results also serialize and plot | Numerical functions, I/O, scheduling and file jobs in separate libraries | Enables standalone, native and Python reuse; the convenient domain-level path is less obvious |
| Model parameters | File/directory discovery inside the solver and fallback to the header | Caller-selected header slot or exact ECSV file | Makes provenance deterministic and removes ad hoc discovery; requires explicit setup |
| Fitting | Four selectable model families and fixed report conventions | Gainlintrend implementation plus an ordered runtime model descriptor | Preserves the supported fit while allowing flexible parameter transport |
| Acquisition | Mostly completed sweep/timestream inputs | Index and status with explicit completion evidence and packet diagnostics | Supports rolling inspection and imperfect coverage without inventing samples |
| Python | Independent scientific implementation | Independent implementation plus optional Kidscpp bindings and parity gate | Keeps Python installation independent; offers a native backend where installed |

The old design was not intrinsically simple internally. `KidsData` combines
bitmask kinds, traits, CRTP, variant registration and WCS inheritance. Its
**user-facing nouns and call sequence**, however, were easier to recognize.
V3 should recover that convenience without restoring the whole hierarchy or
putting file discovery back inside mathematical routines.

## Canonical vocabulary and ownership

Current Tolteca v3 decisions and working code are authoritative where older
Tolteca, taco_recipes or Citlali differ. Use the older code to preserve familiar
scientific names and caller intent, not to restore superseded responsibilities.

| Concept | Preferred C++ vocabulary | Evidence / intent |
| --- | --- | --- |
| Reduction operations | `kids::reduce` | User-selected name; Python `sweep_reduce` / `timestream_reduce` and recipe `reduce_*` entry points |
| Acquisition / file metadata | acquisition metadata | Current v3 reader `.meta`; opening a file does not prepare processing data |
| Recorded structure | block index, probe axis, channel axis | V3 `.block_index`, `ToltecBlockIndex`, `probe_axis`, `chan_axis` |
| Processing preparation | `BlockIdentify`, blocks and block views | Current v3 `tolteca_kids` entry point and `ToltecBlockView` / `ToltecBlocksView` |
| Sweep reduction | `SweepReduce`, `SweepReduceConfig`, `ReducedSweep` / `SweepView` | Current v3 step/config/view vocabulary |
| Timestream reduction | `TimestreamReduce`, `TimestreamReduceConfig`, `TimestreamView` | Current v3 vocabulary; reduction can contain multiple scientific steps |
| Model data | `ModelParamsTable`, `model_params`, `model_params_table` | V2 `KidsModelParamsTable`; current v3 block properties; native `Header.Toltec.ModelParams` |
| Model fitting / result | `SweepFitter`, `SweepFitResult`, fit report | Existing Kidscpp names and Citlali `load_fit_report` |
| I/Q → x/r | `TimeStreamSolver`, solve | Existing Kidscpp/Citlali scientific operation, within a timestream reduction workflow |

C++ need not repeat the `Kids` prefix inside the `kids` namespace, so
`kids::ModelParamsTable` conveys the established `KidsModelParamsTable` concept.
This table is a proposed naming contract; it does not claim these replacement
C++ symbols have already been implemented.

Two current C++ abstractions should change more than spelling:

- **`SweepPlan`: remove it from the normal public route.** A caller selects a
  block and channels, supplies `SweepReduceConfig`, and runs `SweepReduce`.
  That step uses the block's probe axis and recorded sample bounds. Numerical
  functions can accept explicit sample intervals, as Python's
  `reduce_sweep_samples` does. Keep optional frequency grouping and column maps
  as implementation details or explicit numerical options. Do not rename the
  same bag of arrays to `SweepContext`: a step context describes an execution
  and its results, not a precomputed sample map. Preserve both existing dwell
  and frequency grouping semantics during the eventual API change.
- **`Calibration`: use `ModelParamsTable`.** The object contains KIDs model
  parameters, channel IDs, model schema, fit flags and provenance, whether it
  came from the file header or a fit report. It is not a general telescope
  calibration object. Keep channel alignment and precomputed coefficients as
  solver state instead of requiring a public `PreparedCalibration` object.
  Low-level solver tests/bindings can still access reusable prepared state when
  necessary, without making that the main domain vocabulary.

The ownership boundary is:

| Layer | Owns | Boundary |
| --- | --- | --- |
| `tolteca_datamodels` / C++ file reader | Opening, native schema, acquisition metadata, input selection; at most an explicitly requested structural block index | Normally operates at the acquisition/file level; does not create processing trees or reduced products |
| `tolteca_kids` / C++ `kids::reduce` processing API | Explicit block recognition/preparation workflow, working data organization and block views, sweep/timestream steps and products | May request the reader's structural index; owns turning it into processing data and subsequent execution |
| `tolteca_kidsproc` / C++ scientific routines | Generic repetition averaging, signal/model operations and analyses | Consume explicit arrays/views and bounds; no file discovery or processing-tree management |

The current Python implementation exposes structural inspection through the
reader's `.block_index`; `prepare_kids_data` explicitly requests it and builds
`raw`, shared block/axis tables and block scopes. This reader capability is the
upper bound of datamodels responsibility, not a reason to move KIDs processing
into the file layer. The C++ standalone tool must perform both layers when
invoked on a file; its caller need not construct the block data in advance.

The same names do not imply identical current capabilities: Python
`TimestreamReduce` currently provides signal preparation and configured spectra;
its `compute_r_x` option handles supplied r/x signals and does not solve raw I/Q.
C++ `TimeStreamSolver` performs that solve. Keep *reduce*, *fit*, *solve*, and
*analysis* distinct rather than claiming parity because names match.

## Acquisition level does not replace block-level types

The latest decisions in the Python task **work_on_tolteca_kids_and_kidsproc**
make this distinction explicit. File access and acquisition metadata belong to
`tolteca_datamodels`, with explicitly requested structural block inspection.
`tolteca_kids` owns preparation of the processing tree, block/result views,
`SweepReduce` and `TimestreamReduce`. Instrument-independent calculations and
signal views belong to `tolteca_kidsproc`. Reading acquisition metadata must not
implicitly create a processing tree or calculate products.

The Python ownership move is implemented in its uncommitted working tree: `prepare_kids_data` is the explicit
transition into processing; results remain under `blocks/<id>/sweep` or the
timestream block scope. The live working tree, rather than its earlier slide
deck or Git HEAD alone, records these new boundaries. Older snapshots that place `SweepReducer` in datamodels predate this decision.

This does **not** make sweep and timestream interchangeable, nor does it make
CRTP unnecessary because processing moved to an acquisition container:

- Acquisition structure answers which blocks exist, their ranges, kinds and
  completion evidence. The collection can be handled uniformly.
- Block-level scientific views answer what the data mean. Sweeps provide I/Q
  and frequency; timestreams provide I/Q and time/sampling information.
- Operations select compatible views. Sweep averaging/fitting and timestream
  solving remain different algorithms even when their input arrays share a
  storage representation.

V3 currently replaces much of the old data-object CRTP with concrete records
and separate functions. That was an implementation choice, not a requirement of
acquisition-level design. In fact, the new public API lacks a comparably clear
common signal-view vocabulary, which contributes to the user's concern.

**Proposed:** introduce a small scientific view surface aligned with Python's
`S21View`, `SweepView` and `TimestreamView`. These would borrow Eigen data and
coordinate/axis selections, with explicit owner lifetimes. They need not own
another copy or reproduce xarray's object hierarchy. A small CRTP signal mixin is
reasonable when it implements shared operations in terms of derived I/Q access;
composition and constrained free functions are alternatives with the same
opportunity for static dispatch. Choose based on the actual shared behavior,
not a rule banning CRTP. Retain the existing model CRTP independently.

In a mixed acquisition, a workflow can inspect `data_kind` and dispatch once
to a concrete block operation. This need not introduce virtual calls per sample.
Neither Python's current workflow nor every future acquisition encoding should
be described as already supporting arbitrary mixed-kind files.

## Actual component and entity boundaries

The [CMake targets](../CMakeLists.txt) separate dependency costs:

- `kids::reduction`: Eigen-based acquisition analysis, sweep reduction and
  timestream solving.
- `kids::fitting`: channel fitting with Ceres through Tula.
- `kids::io`: NetCDF and Tula ECSV readers/writers over reduction records.
- `kids::workflow`: file jobs and GrPPI scheduling; depends on I/O and fitting.
- `kids::kids`: the compatibility API used by Citlali, linked to the new
  reduction and I/O layers.
- Python `_core` and `_native`: expose reduction primitives and the broader
  workflow respectively. CLI/YAML jobs use workflow as well.

These are CMake target names, **not a matching set of C++ namespaces**.
In particular, fitting functions/types are currently in `kids::reduction`.

The acquisition representation is also distributed:

| Record | Contains |
| --- | --- |
| `AcquisitionInfo` | Observation identity, channel IDs, acquisition settings and metadata, exposed by the reader |
| `AcquisitionIndex` | Received sample range and block/probe/channel tables |
| `IndexedAcquisition` | Index plus completion/coverage/packet status; no raw I/Q or full observation metadata |
| `SweepPlan` | A copy of the index, selected channels, column mapping and bins/sample spans |
| `ReducedSweep` | A copy of the plan and reduced numerical arrays |
| `Calibration` | Channel IDs, model descriptor, dynamic parameter matrix, provenance and optional fitted output fields |
| `PreparedCalibration` | Validated/aligned solver coefficients with private state |
| `FittedSweep` | Block ID, model parameter table and channel diagnostics |

These distinctions have reasons: a *probe* is an observed LO dwell, while a
*bin* can combine several probes at the same frequency. A *channel ID* is an
original tone identity, while a selected array column is a position. Keep those
semantic differences and use `Eigen::Index` consistently; new wrapper types for
every integer would add little here.

The current scientific data flow is:

1. Inspect acquisition metadata/types/LO/counters once to obtain tables and
   completion status.
2. Select complete blocks/channels and prepare numerical sample spans.
3. Read paired received I/Q, reduce each bin, and optionally fit channels.
4. Serialize fit parameters and diagnostics as `{file_stem}.ecsv`, with optional
   reduced NetCDF and axis-table products.
5. For timestreams, read the explicitly supplied model parameters, prepare solver coefficients once,
   then solve chunks and serialize outputs.

## Specific problems to fix

1. **Domain dependencies run backwards in the headers.**
   [`AcquisitionIndex`](../include/kids/reduce/sweep.h) is declared in
   `sweep.h`; [`acquisition.h`](../include/kids/data/acquisition.h) includes
   it. Acquisition concepts should be independent of sweep reduction. Similarly,
   [`workflow.h`](../include/kids/reduce/workflow.h) uses the workflow
   namespace but resides under `reduction/`. Align the public map and document
   how it relates to CMake components.

2. **Job reuse changes a field's meaning.**
   [`FitJob`](../include/kids/reduce/workflow.h) contains a whole
   `SweepJob`, but `sweep.output` means fit ECSV in this context rather than
   reduced-sweep NetCDF. Share an input/selection record, not an output-bearing
   job. Keep fit report and optional reduced-data destinations explicit.

3. **Valid plans are mutable collections of coupled arrays.**
   Index row ranges, channel mappings and bin spans must agree. Public fields
   let callers invalidate them after construction, so implementations must
   repeatedly defend their assumptions. Use validated construction and
   read-only access for coupled state, following the approach already used by
   `PreparedCalibration`. Independent option/diagnostic records can remain
   simple structs. Read-only Python properties do not make C++ records immutable.

4. **Ownership is safe but can be redundant.**
   [`prepare_sweep`](../src/kids/reduce/sweep.cpp) copies the index and
   [`reduce_sweep`](../src/kids/reduce/sweep.cpp) copies the plan. This is
   a source-level fact, not evidence of a measured bottleneck. First measure
   copies for long/many-block acquisitions. Then consider move ownership or an
   owned snapshot plus explicit views. Do not introduce pervasive `shared_ptr`
   merely to avoid small copies. Per-channel fitting also makes contiguous
   vector copies from the row-major reduced arrays; “zero-copy backend” would
   overstate the current system.

5. **Mathematics uses insufficiently named slots.**
   [`timestream.cpp`](../src/kids/reduce/timestream.cpp) resolves the model
   schema but subsequently uses numeric parameter/coefficient positions.
   Name those positions through model-local indices or accessors over the same
   Eigen storage. Dynamic serialized parameter columns and statically compiled
   model equations are compatible; naming internal slots need not hard-code a
   universal report schema.

6. **Compatibility is present but not clearly bounded for readers.**
   Live Citlali code still calls `kids::TimeStreamSolver` through
   [`KidsDataProc`](../../citlali/include/citlali/core/engine/kidsproc.h).
   The adapter uses the native model-preparation and solve kernels, while
   retaining its existing result/PSD behavior. Describe this as a supported
   adapter, keep it thin, and preserve forwarding headers during migration.

## Patterns worth using

### Domain facades over explicit numerical functions

Provide one obvious public route for file reading, explicit block preparation, sweep reduction,
fitting and timestream solving. A callable fitter or solver with reusable
options/workspace can be an ordinary non-virtual class. Keep the primitive
functions available to bindings and focused tests. Separate serialization from
the result, while making the complete file workflow easy to call.

For validated records, use constructors/factories and private coupled state;
for independent options, use plain structs. This follows the
[C++ Core Guidelines distinction between invariant-bearing classes and records](https://isocpp.github.io/CppCoreGuidelines/CppCoreGuidelines#c2-use-class-if-the-class-has-an-invariant-use-struct-if-the-data-members-can-vary-independently).
This is a proposed API direction, not an implemented rename or new framework.

### Static numerical kernels; runtime selection outside them

Keep Eigen arithmetic and scalar-templated model equations. Ceres autodiff
requires evaluation on its differentiation scalar as well as ordinary floating
point; its [AutoDiffCostFunction interface](https://ceres-solver.readthedocs.io/latest/nnls_modeling.html#autodiffcostfunction)
is designed for templated functors. Current `ModelBase<Derived>` is small and
useful. A direct constrained function could also work; CRTP itself is not what
guarantees speed. Concrete types, inlining, array layout and optimization matter.

Use concepts to state genuinely generic requirements. C++23 explicit-object
parameters can remove some CRTP forwarding boilerplate, as described in
[WG21 P0847R7](https://www.open-std.org/jtc1/sc22/wg21/docs/papers/2021/p0847r7.html).
They are an optional cleanup, not a reason to rewrite working model code.
Continue to follow [Eigen's documented argument/view patterns](https://libeigen.gitlab.io/eigen/docs-nightly/TopicFunctionTakingEigenTypes.html)
rather than building a generic arithmetic layer that reimplements Eigen.
The linked Eigen page is nightly documentation; this recommendation does not
assert that the installed Spack closure has migrated from Eigen 3.4 to Eigen 5.

For a known finite set of configuration choices, consider an enum or
`std::variant`, for example model parameters from a header slot versus an exact
ECSV fit report. This can
eliminate invalid optional/boolean combinations. If model families grow, dispatch
once to the selected compiled fitter/solver; keep the inner equation specialized.
Runtime descriptors transport names, units and values, not arbitrary executable
equations.

### Microsoft Proxy, now ngcpp/proxy

The [Microsoft repository](https://github.com/microsoft/proxy) was archived on
2026-01-29 and directs active development to ngcpp. The reviewed release is
[Proxy 4.1.0](https://github.com/ngcpp/proxy/releases/tag/4.1.0), released in June
2026. Proxy is a header-only C++20 facility for non-intrusive runtime
polymorphism, with ownership/lifetime policies and configurable interfaces.

It could be useful if Kidscpp needs interchangeable source implementations or
independently implemented whole fitter backends behind a stable source-level
interface. It avoids forcing implementation classes to inherit a common base.
That advantage should be compared with a small ordinary virtual interface when
we own the implementations. It does not automatically provide a stable binary
plugin ABI.

The normal erased call still has runtime indirection. The
[Proxy FAQ](https://ngcpp.github.io/proxy/faq) distinguishes it from statically
specialized CRTP. Release 4.1's `reinterpret_invoke` optimization needs the
concrete contained pointer type already known; it does not make arbitrary
runtime dispatch equivalent to a statically known call.

**Recommendation:** do not adopt Proxy throughout v3. Current Kidscpp has one
native reader and one production fit family, so much of the proposed
polymorphism would be anticipatory. Evaluate it at one coarse operation boundary
when a real second implementation exists. Keep Eigen loops and Ceres templated
residuals inside the concrete implementation. Neither upstream microbenchmarks
nor the library's design establish a Kidscpp performance improvement; none was
measured in this review.

### Execution remains a separate concern

GrPPI provides a uniform pattern API, including map/reduce, stencil,
divide-and-conquer, pipeline, farm, filters, windowed reduction and iteration.
See the [upstream API](https://github.com/jdgarciauc3m/grppi), the
[original paper](https://doi.org/10.1002/cpe.4175), and the existing
[local assessment](grppi-assessment.md). Kidscpp currently needs map;
Citlali also uses pipeline/farm. Proxy addresses runtime object substitution,
not those execution semantics.

[oneTBB flow graphs](https://uxlfoundation.github.io/oneTBB/main/specification/source/flow_graph.html)
and [Taskflow's typed DataPipe](https://taskflow.github.io/taskflow/classtf_1_1DataPipe.html)
are credible candidates if execution requirements change. Taskflow now has typed
pipeline data support; a blanket claim that it cannot carry pipeline data would
be inaccurate. [P2300](https://www.open-std.org/jtc1/sc22/wg21/docs/papers/2024/p2300r10.html)
and [stdexec](https://github.com/NVIDIA/stdexec) address sender/receiver
composition, but adopting them would not by itself reproduce the whole GrPPI
pattern contract. Retain GrPPI until ordering, bounded flow, errors and explicit
thread budgets are demonstrated for both applications.

[Boost.PolyCollection](https://www.boost.org/latest/doc/html/poly_collection.html)
is another established approach for heterogeneous object collections. That
problem does not match dense channel/sample arrays of one numerical type, and
regrouping tones by concrete object type would work against the required tone
ordering. No adoption is recommended here.

## Proposed organization and sequence

Organize the public route around file I/O, data/views, `kids::reduce` steps and
KIDs models. Use `kids/io/`, `kids/data/`, `kids/reduce/` and `kids/model/` as the
proposed header map. Data includes acquisition metadata, block/axis tables and
sweep/timestream views. Reduction owns explicit block preparation and configured
steps; models include equations and parameter tables. Fitters and solvers retain
familiar scientific names. Build targets can still isolate Eigen, Ceres and I/O
dependencies; those packaging divisions need not create another public domain
vocabulary. Keep GrPPI execution and the small array routines behind the steps.
Preserve the existing scientific libraries and avoid a universal data base class,
custom expression system or new task runtime as part of this cleanup.

1. Adopt the vocabulary above, align names and headers, and keep acquisition /
   block data independent of sweep algorithms. Maintain compatibility includes.
2. Split shared input selection from output-specific steps; use `ModelParamsTable`
   and named numerical slots, with explicit header/file provenance.
3. Replace the public plan route with block/probe selections and reduction steps;
   measure ownership costs before changing storage.
4. Keep Citlali and Python bindings as adapters to the same primitives. Continue
   independent Python parity without requiring a native build for Tolteca users.
5. Prototype runtime type erasure only when a second backend needs it.

Acceptance should preserve channel count/order, flags, completion provenance,
packet-gap behavior, units, paired frequency/I/Q handling and model values.
Measure cold startup, resident operation latency, allocations/RSS, compile time
and 13-process bursts before claiming an improvement. Use distinct input files
for deployment-representative burst measurements. The existing single-file
burst benchmark is useful local evidence but does not establish telescope
throughput or the effect of a proposed architecture change.
