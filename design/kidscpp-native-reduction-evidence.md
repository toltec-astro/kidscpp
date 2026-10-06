# Kidscpp architecture and native reduction: evidence

Updated October 6, 2026 for the implemented API refactor on `v3.x`, based on
`02836a5`. Deliverables: [architecture review](architecture-review.md),
[implementation and migration](native-implementation.md),
[editable slides](kidscpp-native-reduction.md),
[offline HTML](kidscpp-native-reduction.html), and [PDF](kidscpp-native-reduction.pdf).
The earlier review is a dated audit; the current slides and implementation guide
show the resulting API. The API refactor is committed as `fd4c558`; the acquisition follow-up adds
validation and evidence. These development checkpoints are not a released
package version.

## Authoritative vocabulary and ownership

The settled step is **BlockIdentify**. The normal processing sequence is
`BlockIdentify → SweepReduce / TimestreamReduce → DataProdOutput`; sweep fitting
adds `SweepFitter` before output. C++ uses the `kids::reduce` API namespace and
Python exposes `kidscpp.reduce` and the optional `kidscpp.workflow` interface.

The requested Python task **work_on_tolteca_kids_and_kidsproc** was located in the
app. App turn retrieval returned empty items, so its matching local transcript
was read, restricted to relevant user/assistant messages, and compared with the
current Python working tree. The user's final naming correction takes precedence.
No messages were sent to that task and no Python-workspace files were changed.

Current Python source provides `open_toltec_kids`, the reader's structural
`block_index`, `tolteca_kids.BlockIdentify`, `SweepReduce`, and
`tolteca_kidsproc.reduction.reduce_sweep_samples`. Opening a file does not run
block identification. Datamodels owns file metadata and structural I/O; the KIDs
processing layer owns explicit identification and scientific steps. Python uses
a DataTree; C++ uses owning tables/results and borrowed numerical views. Equivalent
responsibilities do not require identical container implementations.

## Sources and historical limits

| Source | Inspected revision / scope |
| --- | --- |
| Kidscpp | `v3.x`, baseline `02836a5`, plus this API refactor |
| Tula | `v3.x`, `c688da0`; no changes in this refactor |
| Actual legacy Kidscpp | `/Users/ma/Codes/toltec/toltec_astro/kidscpp`, `v1.x`, `4a3428e` |
| Older reference | `cpp/refs/kidscpp`, `v0.1.x`, `5aaf812` |
| Python v3 | Sibling Python workspace; active working tree, not reproducible from HEAD alone |
| Legacy Tolteca | `/Users/ma/Codes/toltec/toltec_astro/tolteca`, `54f8823`; `KidsModelParamsTable`, sweep/multisweep/timestream vocabulary |
| Taco recipes | `/Users/ma/Codes/toltec/toltec_astro/taco_recipes`, `c9e7364`; reduce, sweep check, tone match and model tables |
| Citlali | `ceb4335c`; existing `KidsDataProc` / `TimeStreamSolver` caller, untouched |
| Tlaloc | `codex/kids-model-ecsv`, `e930bcc` plus existing local model transport changes; untouched |

No separately labeled Kidscpp v2 checkout was identified. Historical claims are
grounded in these inspected sources rather than an invented v1→v2→v3 chronology.
No telescope execution or deployment is claimed.

## Claim-to-source map

Paths are relative to Kidscpp unless a sibling project is named. CMake targets
are dependency boundaries; the optional `kids::workflow` target contributes
operations in the `kids::reduce` C++ namespace.

| Slides / topic | Primary sources |
| --- | --- |
| 2–5: public API and build components | `CMakeLists.txt`, `cmake/kidscppConfig.cmake.in`, `include/kids/{data,model,reduce,io}/`, `src/kids/main.cpp` |
| 6–8: tables, acquisition and signal views | `data/{axes,acquisition,views}.h`, `io/toltec.h`; Python `tolteca_kids/block_identify.py` and datamodels' TolTEC index schemas |
| 9: explicit identification and sweep reduction | `reduce/{block_identify,sweep}.h`, `src/kids/reduce/{acquisition,sweep,workflow}.cpp` |
| 10: fitter/model relations | `data/model_params.h`, `model/{schema,gainlintrend}.h`, `reduce/fit.h`, `src/kids/reduce/fit.cpp`; Tula `include/tula/ceres/fit.h` |
| 11: timestream solver and output | `reduce/{timestream,output,workflow}.h`, corresponding sources and `src/kids/io/writer.cpp` |
| 12: completion, coverage and received samples | [normative conformance contract](cross-language-conformance.md), `data/acquisition.h`, `tests/conformance/` |
| 13: ownership and copying | `reduce/sweep.h`, `src/kids/reduce/sweep.cpp`, `data/views.h`, Python bindings |
| 14: Citlali adapter | Citlali `include/citlali/core/engine/kidsproc.h`; Kidscpp `src/kids/timestream/solver.cpp` |
| 15–16: Python ownership and backend | Python `tolteca_kids/{block_identify,sweep_reduce,timestream_reduce}.py`, `tolteca_kidsproc/reduction.py`; Kidscpp `python/bindings/`, `tests/python_parity/test_parity.py` |
| 17–18: API migration and jobs | `reduce/{sweep,timestream,workflow,output}.h`, [implementation guide](native-implementation.md) |
| 19–22: patterns and implementation status | `data/views.h`, `model/gainlintrend.h`, review and primary research below |
| 23: Tlaloc model transport | Tlaloc `src/Toltec{TuneReport,ModelHeader,ModelWire}.h`; [fitting contract](fitting.md) |
| 24–26: runnable examples | [example extractor and runner](probes/kidscpp_slide_examples.py) |

Header references without `include/kids/` have that prefix. Source diagrams
separately describe data flow, containment and target dependencies.

## Implemented changes and limits

- `SweepPlan` is removed. `SweepReduce` builds private grouping/column mappings
  and transfers one owning `BlockIndex` into the flat `ReducedSweep` result.
- `SweepView` and `TimestreamView` are real borrowed Eigen views sharing a small
  `S21View<Derived>` CRTP mixin, used by fitting and solving. Ceres model CRTP is
  retained. Eigen supplies the numerical expressions and reductions.
- `ModelParamsTable` names model data. `TimeStreamSolver` owns aligned rows and
  reusable inverse coefficients. Model-local named parameter indices replace
  unexplained integer positions in the equations and fitter setup.
- `SweepInput` is shared input configuration; `SweepJob` and `FitJob` each own
  their output destination. `DataProdOutput` handles product publication.
- CLI `--model-params*` and YAML `model_params` are canonical. Old calibration
  spellings remain input aliases; conflicting YAML forms fail. Existing wire
  names, `kids.reduction/1`, flag bits, row ordering and the Citlali adapter's
  legacy public fields remain compatible. `kidscpp.reduction` is a module alias,
  not compatibility for every removed Python class/function.
- C++ result/table records are mutable. Read-only Python properties do not
  establish C++ invariants. Borrowed views do not own their input arrays, and
  complete workflows/per-channel fitting are not zero-copy.
- Model descriptors support variable parameter tables; a new executable model
  still needs an implementation. Gainlintrend remains the only fitted family.
- Rolling status is a snapshot API, not a continuously running service. Full
  independent Python parity for fitting, raw-I/Q inverse solving, and rolling
  state is not claimed. Current Python TimestreamReduce includes signal/PSD
  preparation rather than an independent copy of the native inverse solver.
- GrPPI remains. No Proxy, replacement scheduler or arithmetic abstraction was
  added. The research below informed the choices; those alternatives were not
  performance-tested.

## Primary research, checked October 2026


- [Microsoft Proxy archive and project transfer](https://github.com/microsoft/proxy)
  — archived 2026-01-29; active work moved to ngcpp.
- [ngcpp/proxy](https://github.com/ngcpp/proxy),
  [4.1.0 release](https://github.com/ngcpp/proxy/releases/tag/4.1.0),
  [FAQ](https://ngcpp.github.io/proxy/faq) — C++20 non-intrusive runtime
  polymorphism. Ordinary erased calls have indirection; the new direct invocation
  hook requires the concrete contained pointer type to be known.
- [Core Guidelines C.2](https://isocpp.github.io/CppCoreGuidelines/CppCoreGuidelines#c2-use-class-if-the-class-has-an-invariant-use-struct-if-the-data-members-can-vary-independently)
  — classes for invariants; records for independently varying fields.
- [WG21 P0847R7](https://www.open-std.org/jtc1/sc22/wg21/docs/papers/2021/p0847r7.html)
  — explicit-object parameters and alternatives to some CRTP patterns.
- [Ceres nonlinear modeling](https://ceres-solver.readthedocs.io/latest/nnls_modeling.html#autodiffcostfunction)
  — scalar-templated autodiff functors.
- [Eigen function arguments](https://libeigen.gitlab.io/eigen/docs-nightly/TopicFunctionTakingEigenTypes.html)
  — expression-aware arguments and references. Nightly documentation is not a
  claim that the current complete dependency closure uses Eigen 5.
- [GrPPI](https://github.com/jdgarciauc3m/grppi),
  [2017 paper](https://doi.org/10.1002/cpe.4175) and local
  [assessment](grppi-assessment.md) — uniform pattern/execution distinction.
  The publisher's full text did not reopen through the web tool in this review;
  the paper's indexed abstract, upstream API, and existing local assessment were
  available. No claim of a newly completed full-paper review is made.
- [oneTBB flow graph](https://uxlfoundation.github.io/oneTBB/main/specification/source/flow_graph.html),
  [Taskflow DataPipe](https://taskflow.github.io/taskflow/classtf_1_1DataPipe.html),
  [P2300R10](https://www.open-std.org/jtc1/sc22/wg21/docs/papers/2024/p2300r10.html),
  [stdexec](https://github.com/NVIDIA/stdexec) — current execution alternatives;
  no demonstrated full GrPPI replacement for both applications in this review.
- [Boost.PolyCollection](https://www.boost.org/latest/doc/html/poly_collection.html)
  — heterogeneous object collections; not a match for homogeneous numerical tone
  arrays here.

## Validation of this implementation

| Gate | Result |
| --- | --- |
| Native Release build / sequential CTest | 59/59 passed |
| Python-enabled Release build / sequential CTest | 60/60 passed, including the binding-contract suite |
| Installed cross-workspace Python parity gate | 15/15 passed, including staged acquisition files |
| Installed C++ consumers | Reduction-only, fitting, legacy, legacy-model and Tlaloc consumers passed |
| Isolated Eigen 5 numerical-core build | 12/12 passed; the full dependency stack still uses Eigen 3.4 |
| Runnable slide examples | Both C++ examples and CLI/YAML examples passed against reference data |

The parity adapter now uses the current Python BlockIdentify/SweepReduce
boundary. It checks LO reset identification; independent dwell arithmetic with
nonfinite, uncertainty, short and revisited dwell cases; reference block/axis
columns and units; both reference sweep blocks and reordered channels. Native
threaded/sequential fit and header-solve results are compared with the native
CLI, and bound DataProdOutput writes ECSV/NetCDF products. These last checks are
interface equivalence, not independent Python science implementations.
Nondeterministic `fit_seconds` is excluded from fitted-table equality. The
[acquisition follow-up](acquisition-validation.md) adds five incremental file
states with both unwritten and prepopulated spare slots, plus a compiled Tlaloc
model round trip. Both cross-repository CTest entries and Tlaloc's four existing
non-hardware tests pass.

The unchanged scientific contract is tested with frozen fixtures and native
coverage/packet/selection tests. CLI tests also cover the old/new model-parameter
YAML spellings and reject ambiguous configuration. Existing legacy metadata tests
share a temporary filename, so CTest was run sequentially.

The slide runner extracts the displayed C++ and shell/YAML examples verbatim.
Its sweep example yields 177 bins × 633 channels and 633 fitted rows; its solver
produces 256 × 633 arrays. Model accumulation 524288 and data accumulation
2097152 give normalization 4. CLI status, fit with probe output and YAML run all
produce expected products. Reference observation 131289 inputs remain read-only.

```sh
# From the C++ workspace:
python3 kidscpp/design/probes/kidscpp_slide_examples.py
# See python/README.md for the installed-package parity command and scope.
```

The API refactor was committed as `fd4c558`; the acquisition follow-up adds tests
and evidence without changing the scientific kernels.

## Performance and unchanged scientific output

The [API-refactor comparison](benchmarks/api-refactor/README.md) alternates the
saved baseline CLI (`02836a5`) and the refactored Release CLI, after a warmup pair,
for seven recorded invocations per operation. Startup, input and output are
included. All 34 sweep arrays, 30 fit columns (excluding `fit_seconds`), and 43
solve arrays matched exactly, including NaNs. The solve covers 4,096 samples and
633 channels; fitting covers the last complete 633-tone reference sweep.

Measured medians and raw timings are in
[results-macos.json](benchmarks/api-refactor/results-macos.json). This is an API
cleanup, not an established speedup. These short, warm-filesystem single-process
measurements do not establish cold-start, thirteen-distinct-ROACH, or acquisition
throughput. No runtime replacement was benchmarked. Older V1/V3 measurements
remain in [the fitting benchmark](benchmarks/fitting/2026-10-05-v1-parity.json)
and should not be conflated with this before/after API comparison.

The later [13-process acquisition benchmark](benchmarks/acquisition-13/README.md)
measures the actual CLI separately from a stage-instrumented installed-core
consumer. Its input manifest and limits are explicit; it is not a complete
13-ROACH observation.

## Presentation build and validation

The shared [tooling](slides/README.md) uses Marp CLI 4.5.1, Core 5.0.2,
beautiful-mermaid 1.1.3 and Shiki 4.0.2. The deck has 26 slides with editable
Mermaid diagrams and embedded offline rendering assets.

```sh
cd kidscpp/design/slides
npm run build -- ../kidscpp-native-reduction.md
npm run pdf -- ../kidscpp-native-reduction.md
# From the C++ workspace:
node kidscpp/design/probes/check_slides.mjs
```

All 26 slides were visually reviewed at 1280×720, 1024×768 and in rendered PDF
pages. The final edited source-tree slide was re-rendered at both browser sizes
and in PDF. The probe checks every slide's bounds even when `SLIDES=4` limits
screenshot recapture. It reports no bounds violations, console errors or external
requests. Arrow navigation, contents links, overview, presenter mode and deep
links pass. The PDF contains 26 pages without unexpected page splitting.

Screenshots, browser reports and local example outputs are in ignored
`design/slides/.qa/kidscpp-native-reduction/`. Headless Chrome required execution
outside the filesystem sandbox; the offline probe uses a temporary profile.
