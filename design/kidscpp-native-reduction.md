---
marp: true
theme: kids-review
size: 16:9
paginate: true
title: 'Kidscpp v3: architecture and native reduction'
description: 'Architecture review: evolution, component and entity relations, data flow, Python parity, and current C++ organization.'
footer: 'Kidscpp v3 · architecture review · October 2026'
---

<!-- _class: cover -->
<!-- _paginate: false -->

# Kidscpp v3

<p class="subtitle">Architecture and native reduction</p>

<p class="meta">Current components, entities and data flow<br>Shared Tolteca vocabulary and processing boundaries<br>Processing steps and modern C++ choices</p>

---

# Public entry points

| Entry point | Responsibility |
|---|---|
| CLI: `status`, `sweep`, `fit`, `solve`, `run` | Standalone processing and YAML jobs |
| `kids::reduce` | Block identification, reduction, fitting and output steps |
| `kids::io::ToltecReader` | File access, metadata and explicit structural inspection |
| `kids::TimeStreamSolver` | Existing Citlali compatibility adapter |
| Python `kidscpp` | Optional native operations and parity testing |

<p>Current Tolteca v3 supplies the shared vocabulary. Earlier KIDs names remain useful for scientific operations and model tables.</p>

<p class="contents"><a href="#3">Evolution</a> · <a href="#5">Components</a> · <a href="#6">Entities</a> · <a href="#9">Data flow</a> · <a href="#17">Vocabulary</a> · <a href="#20">Proxy</a> · <a href="#24">API examples</a></p>

---

# What changed, and why

| Earlier architecture | V3 architecture | Reason and cost |
|---|---|---|
| `KidsData<kind>` + WCS/CRTP hierarchy | Explicit axis tables and stage records | Shared Python contract; more visible types |
| Callable fitter/solver; results also save and plot | Separate kernels, I/O and workflow | Reuse and independent tests; less convenient navigation |
| Directory search and header fallback | Explicit model parameters | Caller controls provenance; more explicit setup |
| Four fitter model families | Gainlintrend + runtime schema | Stable equation; flexible parameter transport |
| Completed-file processing | Index + completion evidence | Rolling snapshots; more states to explain |

<p class="note">Source baseline: the v1.x checkout and older production snapshot. A separately labeled v2 checkout was not identified.</p>

---

# Current source layout

<div class="cols wide-left"><div>

```text
include/kids/
├── data/         types, axes, acquisition,
│                 model_params, signal views
├── model/        schema, gainlintrend equation
├── reduce/       sweep, timestream, fit,
│                 block_identify, output,
│                 workflow
├── io/toltec.h   reader + product writers
├── core/         compatibility KidsData / WCS
├── timestream/   compatibility solver
└── toltec/       compatibility reader
python/bindings/  core, records, native
```

</div><div>

### Public namespace

`kids::reduce` provides processing operations and their records.

### Dependency boundaries

CMake components choose Eigen-only, fitting, I/O, or the complete workflow.

### Compatibility

Existing Citlali headers continue to call the native numerical core.

</div></div>

---

# Current component dependencies

<div class="diagram small">

```mermaid
flowchart LR
  W[kids::workflow] -->|links| IO[kids::io]
  W -->|links| F[kids::fitting]
  IO -->|links| R[kids::reduce]
  F -->|links| R
```

</div>

| Component | External facilities |
|---|---|
| Reduction | Eigen arrays and views |
| Fitting / I/O | Tula Ceres helper / NetCDF and Tula ECSV |
| Workflow | Tula GrPPI policies and logging |

<p class="note">CMake targets shown. CLI/native jobs call workflow; Python core calls reduce. Compatibility uses reduce and I/O.</p>

---

# Acquisition entities and ownership

<div class="cols">
<div>

### Current containment

```text
IndexedAcquisition
├── index: BlockIndex
│   ├── samples: SampleRange
│   ├── block_table: BlockIndexTable
│   ├── probe_axis: ProbeAxisTable
│   └── chan_axis: ChanAxisTable
└── status: AcquisitionStatus
    ├── blocks: BlockStatus[]
    ├── last_complete / ongoing IDs
    └── optional packet diagnostics
```

</div>
<div>

### Stored separately

`ToltecReader` owns the file handle and exposes `AcquisitionInfo`.

`SampleChunk` owns the read I/Q arrays; read() takes explicit sample bounds.

`IndexedAcquisition` contains neither raw I/Q nor the full observation metadata.

</div>
</div>

<p class="note">The columnar tables own Eigen arrays. Their identities and bounds must agree; public C++ fields currently permit mutation.</p>

---

# Sample, block, probe, channel and bin

| Entity | Meaning | Coordinate or shape |
|---|---|---|
| Sample | One received row | Absolute, half-open `[start, end)` bounds |
| Block | An observed segment with one data kind | Sample, probe and channel row ranges |
| Probe | One contiguous LO dwell in a block | LO, sweep offset, received sample count |
| Channel | Original tone-column identity | `chan`, tone frequency, mask, amplitude, phase |
| Bin | A numerical reduction group | One or more probes, inside one block |

<p>Frequency grouping merges equal LO values within a block. Dwell grouping retains each observed dwell in acquisition order.</p>

<p class="note">A two-sweep, 633-tone acquisition has 2 block rows and 1,266 channel rows. Native reduced arrays use (bin, channel). IDs use Eigen::Index.</p>

---

# Acquisition owns blocks; blocks retain data kinds

<div class="cols"><div>

### Acquisition responsibility

`BlockIdentify` exposes block and shared axis tables, completion, coverage and provenance.

Select block and sample/channel ranges before numerical processing.

</div><div>

### Block responsibility

Sweep: paired I/Q and frequency, then reduced bins and fit parameters.

Timestream: paired I/Q, then solved x/r and flags. Time fields remain in the input chunk.

</div></div>

| C++ view | Shared and distinct capabilities |
|---|---|
| `SweepView` | Borrowed I/Q and frequency matrices |
| `TimestreamView` | Borrowed I/Q for timestream operations |
| `S21View<Derived>` | Small CRTP mixin: I/Q access and Eigen amplitude expression |

<p class="note">Acquisition organization and block-level static dispatch are independent. Views borrow arrays; owners must outlive them.</p>

---

# Sweep reduction data flow

<div class="diagram small">

```mermaid
flowchart LR
  A[BlockIdentify] -->|axes and status| B[SweepReduce]
  B -->|ReducedSweep| C[DataProdOutput]
```

</div>

| Step | Input → output |
|---|---|
| `BlockIdentify` | Native reader → block/probe/channel tables and status |
| `SweepReduce` | Axes + selection + paired I/Q + tone frequencies → reduced arrays |
| `SweepFitter` (optional) | Reduced sweep → model-parameter table and fit diagnostics |
| `DataProdOutput` | Reduced or fitted result → NetCDF or ECSV products |

<p class="note">File jobs select the latest complete sweep by default. Grouping is internal to SweepReduce; outputs record contributing probe IDs.</p>

---

# Fitter types and static equations

<div class="diagram small">

```mermaid
flowchart LR
  A[ReducedSweep] -->|SweepFitter| B[fit_channel]
  B -->|collect| C[SweepFitResult]
```

</div>

<div class="cols">
<div>

### Type relations

`S21WithGainLinTrend` derives from `ModelBase<Derived>`.

`Residuals<Model>` invokes its scalar-templated equation for Ceres autodiff.

</div>
<div>

### Result containment

`ChannelFit`: schema, parameters, input/output frequency, diagnostics.

`SweepFitResult`: block ID, `ModelParamsTable`, per-channel diagnostics.

</div>
</div>

<p class="note">D21 seeds two S21 passes: fixed Qr, then free Qr. All tone rows survive; flags and fallback frequencies identify poor fits.</p>

---

# Timestream solving uses KIDs model parameters

<div class="diagram small">

```mermaid
flowchart LR
  A[BlockIdentify] -->|axes and status| B[TimestreamReduce]
  B -->|x, r and flags| C[DataProdOutput]
```

</div>

- `ModelParamsTable` contains model schema, channel rows, parameters and fit flags.
- Read it from an explicit header slot or exact ECSV fit report.
- `TimeStreamSolver` aligns rows and owns reusable coefficients.
- `TimestreamReduce` schedules Eigen chunk solves through GrPPI.
- `DataProdOutput` opens the chunked NetCDF writer; finalization publishes it.

<p class="note">Each worker owns its scratch arrays. A prepared solver is read-only and reusable across chunks; no global pool is created.</p>

---

# Completion and packet coverage are separate

| Evidence | Interpretation |
|---|---|
| Successor block or confirmed sample boundary | Preceding block is complete |
| Scheduled post-sweep subprocess | Caller contract closes the latest block |
| Unconfirmed rolling tail | Ongoing block |
| Opt-in 90% coverage heuristic | Likely complete; provenance remains marked |
| Missing packets inside a probe | Coverage defect, even in a completed block |

<p>Only received frequency/I/Q pairs enter the fit. Missing samples do not create synthetic rows or shift data onto an assumed frequency grid.</p>

<p class="note">Preallocated header slots do not count acquired blocks. Rolling support supplies refreshed snapshots and status; it is not a background acquisition service.</p>

---

# Data ownership and views

<div class="diagram small">

```mermaid
flowchart LR
  A[BlockIndex] -->|copy or move once| B[ReducedSweep.index]
  C[Borrowed I/Q] -->|Eigen means and stddev| D[Owned output arrays]
```

</div>

<div class="cols"><div>

### Owning results

Reduced arrays, block/axis tables and bin provenance survive closing the reader.

Grouping is built inside `SweepReduce`; no separate public plan is copied into the result.

</div><div>

### Borrowed computation

`SweepView` and `TimestreamView` borrow Eigen arrays.

Step boundaries validate coupled shapes and identities. Python exposes read-only result arrays.

</div></div>

<p class="note">Channel fitting extracts contiguous vectors. I/Q array borrowing does not make the full workflow zero-copy.</p>

---

# Citlali and the new API share a solver kernel

<div class="diagram">

```mermaid
flowchart LR
  A[Citlali] -->|calls| B[TimeStreamSolver]
  C[CLI / Python] -->|call| D[Workflow]
  B -->|uses| E[Native solver]
  D -->|uses| E
```

</div>

- Citlali still supplies `KidsData` and WCS-based records.
- Both routes use `reduce::TimeStreamSolver` and `solve_into`; the adapter retains its diagnostics.
- Native workflows supply axis tables, model-parameter tables and Eigen views.

<p class="note">These are two integration surfaces over the same numerical solver. The compatibility code remains part of the current build.</p>

---

# File access and KIDs processing have distinct owners

| Layer | Owns | Boundary |
|---|---|---|
| `tolteca_datamodels` | File I/O, acquisition metadata, input selection | At most an explicit structural block index |
| `tolteca_kids` | `BlockIdentify`, working tree and block views; `SweepReduce`, `TimestreamReduce`, products | Owns processing, including use of the reader's index |
| `tolteca_kidsproc` | Generic signal operations, repetition averaging, D21 and PSD | Arrays/views and explicit sample bounds |

<p class="path">Open file → BlockIdentify → SweepReduce / TimestreamReduce → DataProdOutput</p>

<p>Datamodels normally stops at the acquisition/file level. Opening metadata does not construct the processing tree or run reduction.</p>

<p class="note">Current v3 is authoritative. Its reader exposes .block_index; tolteca_kids explicitly requests it during preparation. A standalone C++ invocation performs both layers.</p>

---

# Optional Python backend and parity

<div class="cols">
<div>

### Kidscpp installation

```text
kidscpp Python package
├── _core    reduction + Eigen
└── _native  workflow + I/O + fitting
```

NumPy arrays enter through nanobind. Compatible contiguous arrays can be borrowed; owned result views keep their C++ owner alive.

</div>
<div>

### Independent Tolteca implementation

Python keeps xarray, diagnostics and its own installation path.

Parity aligns block/channel identity, dimensions and units before comparing numerical values.

An installed C++ backend is optional.

</div>
</div>

<p class="note">Shared concepts do not require identical class hierarchies. Parity targets axes and sweep reductions. The parity adapter uses current BlockIdentify and SweepReduce; full rolling, fit and solve parity remains broader work.</p>

---

# Use the established KIDs vocabulary

| Previous C++ name | Current public vocabulary | Meaning |
|---|---|---|
| `kids::reduction` | `kids::reduce` | Reduction operations |
| `AcquisitionIndex` | `BlockIndex` and axis tables | Recorded block/probe/channel structure |
| `SweepPlan` | Block selection + `SweepReduce` | Sample grouping stays inside reduction |
| `Calibration` | `ModelParamsTable` | Header or fit-report model parameters |
| `PreparedCalibration` | Internal solver state | Aligned model rows and coefficients |
| `FittedSweep` | `SweepFitResult` | Model parameters and fit diagnostics |

<p class="note">Names follow current Tolteca v3 first, then v2, taco_recipes and Citlali. Python step contexts track execution; C++ returns explicit typed results.</p>

---

# Processing steps and file jobs

<div class="cols"><div>

### Processing steps

```text
BlockIdentify
    ↓ block/axis tables + status
SweepReduce / TimestreamReduce
    ↓ owned scientific result
DataProdOutput
```

Sweep fitting adds `SweepFitter` before output. `TimeStreamSolver` is the scientific operation inside timestream reduction.

</div><div>

### File drivers

`SweepInput` holds input and selection settings.

`SweepJob` owns reduced NetCDF output.

`FitJob` owns fitted ECSV output and optional diagnostics.

Each job has its own output paths. The CLI composes the same library steps.

</div></div>

<p class="note">C++ uses explicit typed values. Python uses its existing DataTree and Tollan step/context infrastructure.</p>

---

# Choose abstraction at the right boundary

| Boundary | Preferred pattern | Purpose |
|---|---|---|
| Signal-view operations and model equations | Templates; small CRTP or direct functions | Share behavior; specialize numerical work |
| Algorithm requirements | C++20 concepts where useful | Readable constraints and diagnostics |
| Block selections and solver state | Ordinary class with invariants | Valid state and explicit ownership |
| Known source or policy alternatives | Enum / `std::variant` | Represent valid choices directly |
| Whole runtime backend | Virtual interface or type erasure if needed | Substitute complete operations |

<p class="note">C++23 explicit-object parameters can replace some CRTP boilerplate. They do not by themselves improve scientific performance. See <a href="https://www.open-std.org/jtc1/sc22/wg21/docs/papers/2021/p0847r7.html">WG21 P0847</a> and the <a href="https://isocpp.github.io/CppCoreGuidelines/CppCoreGuidelines#c2-use-class-if-the-class-has-an-invariant-use-struct-if-the-data-members-can-vary-independently">Core Guidelines</a>.</p>

---

# Proxy: candidate for a runtime boundary

- Microsoft's repository was archived in January 2026. Development moved to `ngcpp/proxy`; the reviewed release is 4.1.0.
- Proxy provides non-intrusive runtime polymorphism with explicit lifetime policies.
- A possible use: interchangeable data sources or a whole fitter backend when multiple implementations exist.
- Keep scalar-templated Ceres equations and Eigen loops statically specialized inside that backend.

<p class="takeaway">Recommendation: defer adoption until a concrete runtime substitution is needed. Compare Proxy with a small virtual interface on that boundary.</p>

<p class="note">Runtime indirection remains. No Kidscpp speedup is established. Sources: <a href="https://github.com/microsoft/proxy">project transfer</a>, <a href="https://github.com/ngcpp/proxy/releases/tag/4.1.0">4.1.0 release</a>, <a href="https://ngcpp.github.io/proxy/faq">Proxy FAQ</a>.</p>

---

# GrPPI and polymorphism solve different problems

| Facility | Role | Recommendation for Kidscpp |
|---|---|---|
| GrPPI | Parallel patterns and execution policies | Retain; Kidscpp uses map, Citlali uses pipeline/farm |
| Proxy / virtual interfaces | Runtime object substitution | Consider only at a required backend boundary |
| oneTBB / Taskflow | Task graphs and pipeline execution | Candidates for a measured execution migration |
| P2300 / stdexec | Sender/receiver composition | Evaluate for an actual asynchronous workflow |

<p>No reviewed replacement has demonstrated the full GrPPI contract needed by both Kidscpp and Citlali.</p>

<p class="note">Taskflow now includes typed DataPipe. Assess ordering, bounded flow, errors and thread budgets, not just map speed. Sources: <a href="https://github.com/jdgarciauc3m/grppi">GrPPI</a>, <a href="https://taskflow.github.io/taskflow/classtf_1_1DataPipe.html">Taskflow</a>, <a href="https://uxlfoundation.github.io/oneTBB/main/specification/source/flow_graph.html">oneTBB</a>, <a href="https://www.open-std.org/jtc1/sc22/wg21/docs/papers/2024/p2300r10.html">P2300</a>.</p>

---

# Current scope and remaining work

| Area | Current implementation | Remaining scope |
|---|---|---|
| Vocabulary | BlockIdentify, reduce, model-parameter tables | Keep cross-project usage aligned |
| Public sweep API | Selection/config + callable step | New acquisition formats need explicit boundaries |
| Static dispatch | Small signal-view and model CRTP | Add model families only with scientific evidence |
| Execution | GrPPI and explicit per-process budgets | Broader hardware / 13-process profiling |
| Optional bindings | Same C++ operations; independent Python parity | Full rolling, fitting and inverse parity |
| Runtime polymorphism | No new dispatch framework | Evaluate only for a concrete second backend |

<p class="note">The acquisition system can continue to launch 13 independent Kidscpp processes. A shared Python service is not required.</p>

---

# Tlaloc model handoff

| ECSV content | Raw NetCDF header |
|---|---|
| Ordered parameter names | `Header.Toltec.ModelParamsHeader` |
| `f_out`, `f_in`, `flag`, parameter values | `Header.Toltec.ModelParams[slot, column, tone]` |
| Model identity, version and parameter units | `model_schema_<slot>` attributes on `ModelParams` |

<div class="cols">
<div>

### Recorded model parameters

- First sweep: previously loaded model parameters
- Second sweep: first sweep's fitted model parameters
- Final ECSV: second sweep's fit

</div>
<div>

### Semi-static model definition

Change models while idle. The next file allocates its parameter layout from the descriptor. Names and dimensions stay fixed during acquisition.

</div>
</div>

<p class="note">Tlaloc transports supported ECSV descriptors without knowing the model equation. Both repeater endpoints must preserve the descriptor.</p>

---

# Native sweep reduction API

```cpp
ki::ToltecReader reader(tune);
auto snapshot = kr::BlockIdentify(
    {.completion = {.last_block_complete = true}})(reader);
const auto block = *snapshot.status.last_complete_block;
auto window = snapshot.index.block_table[block].samples;
auto raw = reader.read(window);
auto sweep = kr::SweepReduce({.blocks = {block}})(
    raw.i, raw.q, snapshot.index, reader.info().channels,
    reader.tone_hz(), reader.info().lo_center_hz, window);
auto fitted = kr::SweepFitter{}(sweep);
```

| Stage | Numerical shape for this example |
|---|---|
| Reduced I/Q, population stddev and frequency | `(177 bins, 633 channels)` |
| Model-parameter table | `(633 channels, model parameter count)` |

<p class="note">Namespaces: <code>ki = kids::io</code>, <code>kr = kids::reduce</code>. Include <code>kids/reduce/workflow.h</code> and link <code>kids::workflow</code>.</p>

---

# Timestream solving API

```cpp
ki::ToltecReader reader(timestream);
auto snapshot = kr::BlockIdentify{}(reader);
auto model_params = reader.model_params_table();
kr::TimeStreamSolver solver(model_params, reader.info().channels);
auto chunk = reader.read({0, 256});
auto divisor = kr::iq_normalization(
    *reader.info().accumlen, 524288.0);
auto solved = kr::TimestreamReduce({.normalization = divisor})(
    {chunk.i, chunk.q}, solver);
```

- `x/r/flags` preserve `(sample, channel)` shape; invalid outputs are flagged NaNs.
- Model parameters: explicit header slot or exact ECSV path.
- Align model rows once; reuse the solver across chunks.

<p class="note">Model accumulation length 524288 is supplied for this observation. The library has no default. DataProdOutput owns the chunked writer.</p>

---

# Standalone CLI and YAML jobs



<div class="cols">
<div>

### Direct invocation

```sh
kidscpp status tune.nc

kidscpp fit tune.nc \
  -o tune.ecsv \
  --probe-output probes.ecsv

kidscpp run solve.yaml
```

Default fitting selects the latest completed sweep. Use `--rolling` for an unconfirmed tail.

</div>
<div>

### `solve.yaml`

```yaml
schema: kids.job/1
operation: solve
input: timestream.nc
output: solved.nc
model_params:
  source: header
  accumlen: 524288
execution:
  mode: seq
  chunk_samples: 4096
```

</div>
</div>

<p class="note">YAML paths are relative to the job file. Unknown keys fail. Kidscpp publishes fresh outputs atomically; the acquisition adapter owns replacement of the current handoff.</p>

