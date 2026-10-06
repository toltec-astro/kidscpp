# Kidscpp architecture and native reduction: evidence

Updated October 6, 2026 for the implemented API refactor on `v3.x`, based on
`02836a5`. Deliverables: [architecture review](architecture-review.md),
[implementation and migration](native-implementation.md),
[editable slides](kidscpp-native-reduction.md),
[offline HTML](kidscpp-native-reduction.html), and [PDF](kidscpp-native-reduction.pdf).
The earlier review is a dated audit; the current slides and implementation guide
show the resulting API. The API refactor is committed as `fd4c558`; the acquisition
follow-up `3de7271` adds validation and evidence. These development checkpoints are not a released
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
| Kidscpp | `v3.x`, API refactor `fd4c558`, acquisition validation `3de7271` |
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
| 15–16: Python ownership and backend | Python `tolteca_kids/{block_identify,sweep_reduce,timestream_reduce}.py`, `tolteca_kidsproc/reduction.py`; Kidscpp `python/bindings/`, `tests/python_parity/{test_parity,test_rolling}.py` |
| 17–18: API migration and jobs | `reduce/{sweep,timestream,workflow,output}.h`, [implementation guide](native-implementation.md) |
| 19–22: patterns and implementation status | `data/views.h`, `model/gainlintrend.h`, review and primary research below |
| 23: Tlaloc model transport | Tlaloc `src/Toltec{TuneReport,ModelHeader,ModelWire}.h`; [fitting contract](fitting.md), [acquisition validation](acquisition-validation.md), `tests/tlaloc_consumer/` |
| 24: acquisition performance | [benchmark method and results](benchmarks/acquisition-13/README.md), [recorded measurements](benchmarks/acquisition-13/results-macos.json), `tests/acquisition_benchmark/` |
| 25–27: runnable examples | [example extractor and runner](probes/kidscpp_slide_examples.py) |

Header references without `include/kids/` have that prefix. Source diagrams
separately describe data flow, containment and target dependencies.

## Implemented changes and limits

- `SweepPlan` is removed. `SweepReduce` builds a channel mapping and follows identified probe intervals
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

## Validation of the API and acquisition checkpoints

| Gate | Result |
| --- | --- |
| Native Release build / sequential CTest | 59/59 passed |
| Python-enabled Release build / sequential CTest | 60/60 passed, including the binding-contract suite |
| Installed cross-workspace Python parity gate | 15/15 passed, including staged acquisition files |
| Installed C++ consumers | Reduction-only, fitting, legacy, legacy-model and Tlaloc consumers passed |
| Isolated Eigen 5 numerical-core build | 12/12 passed; the full dependency stack still uses Eigen 3.4 |
| Runnable slide examples | Both C++ examples passed for complete and first-sweep-only files; CLI/YAML examples passed against reference data |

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
The runner also creates a first-sweep-only file with a reserved second header
slot and compiles the same displayed example. The example maps acquired
`chan_axis.f_tone` rows instead of passing the raw header's allocated capacity;
both one-block and two-block inputs produce the expected shapes.

```sh
# From the C++ workspace:
../python/toltec_astro_dev/.venv/bin/python kidscpp/design/probes/kidscpp_slide_examples.py
# See python/README.md for the installed-package parity command and scope.
```

The API refactor was committed as `fd4c558`; `3de7271` adds acquisition tests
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
13-ROACH observation. Slide 24 reports median burst completion of 0.918 s / 0.779 s
and maximum per-job peak RSS of 45.9 / 46.4 MiB for one / two workers. Three
warm-cache bursts per setting were measured on a local 12-logical-CPU Mac. The
one-worker stage medians are 16.5 ms for preparation (sum of four separate
medians), 478.8 ms for fitting, and 6.0 ms for ECSV output. These are profiler
measurements, separate from actual CLI latency. The default remains one worker;
acquisition-host and full 13-ROACH measurements remain open.

## Presentation build and validation

The shared [tooling](slides/README.md) uses Marp CLI 4.5.1, Core 5.0.2,
beautiful-mermaid 1.1.3 and Shiki 4.0.2. The deck has 27 slides with editable
Mermaid diagrams and embedded offline rendering assets.

```sh
cd kidscpp/design/slides
npm run build -- ../kidscpp-native-reduction.md
npm run pdf -- ../kidscpp-native-reduction.md
# From the C++ workspace:
node kidscpp/design/probes/check_slides.mjs
```

The original 26 slides were visually reviewed at 1280×720, 1024×768 and in rendered
PDF pages. This refresh re-rendered slides 2, 12, 16, 22, 23, the new performance
slide 24, and examples 25–27 at both browser sizes and in PDF. The final benchmark
column labels were checked again on slide 24. The probe checks every slide's
bounds even when `SLIDES` limits screenshot recapture. It reports no bounds
violations, console errors or external
requests. Arrow navigation, contents links, overview, presenter mode and deep
links pass. The PDF contains 27 pages without unexpected page splitting.

Screenshots, browser reports and local example outputs are in ignored
`design/slides/.qa/kidscpp-native-reduction/`. Headless Chrome required execution
outside the filesystem sandbox; the offline probe uses a temporary profile.

## Ordered-probe correction — October 6, 2026

The current working tree supersedes the former grouping policy. BlockIdentify
owns final probe intervals and order. SweepReduce always returns per-probe
population standard deviations and never merges revisited frequencies. Native,
CLI/YAML and binding settings for grouping/disabled uncertainty are removed.
The independent fixture's hand-calculated revisit expectations are now three
rows instead of two. Python configuration cleanup is specified in ACQ-07 for
the separate Python session; the gate exercises mandatory uncertainty outputs.
The fitter sorts only private paired-data storage. Revisited frequencies stay
separate in S21; D21 uses private distinct-frequency means. The source block
index, raw/reduced arrays and output tone order remain unchanged. Earlier test
counts and benchmark results above describe the cited checkpoints, not a new
performance measurement of this correction.
The acquisition/block-data API redesign discussed afterward remains pending.

Validation of this correction:

- Native Release CTest: **62/62**; Python-enabled CTest: **63/63**, including
  binding contracts. Revisited-frequency fixtures now require one-to-one probe
  membership, order, mandatory scatter and independent channel identity.
- Installed Python parity: **13/13**, including incremental files. Two obsolete
  disabled-uncertainty parameterizations were removed. The adapter now calls
  Python `BlockCreate` after `BlockIdentify`, reusing the identified tables;
  detector I/Q reads remain guarded during both steps.
- Reference tune 131289: all **34 sweep arrays** and **30 fit columns** match the
  pre-correction executable exactly (`fit_seconds` excluded); **633 tones**
  retained. Local result: `build-native/probe-contract-reference.json`.
- Displayed C++ and CLI/YAML examples pass again for complete and first-sweep-only
  reference files. Slides 7, 9 and 17 were rebuilt and visually inspected at
  desktop/laptop sizes and in PDF. All 27 slide bounds, offline operation and
  navigation checks pass, with no console errors or external requests.

No new performance claim is made. Python's `compute_uncertainty` option still
requires removal in the separate Python workspace, as described in ACQ-07.

### Fitter working-data boundary

The subsequent clarification permits sorting inside the fitter while preserving
the identified probe axis and its matching raw/reduced arrays. Ascending inputs
skip sorting; other inputs are stably sorted in private storage with I/Q and
uncertainties kept paired. Repeated frequencies remain independent S21
observations. Only the D21 initializer uses a temporary mean I/Q per distinct
frequency, with equal weight for each dwell. Fewer than five distinct usable
frequencies produces a flagged tone row, without dropping the tone.

Validation after this clarification:

- Native Release CTest: **65/65**; Python-enabled CTest: **66/66**; installed
  Python parity: **13/13**.
- Descending and shuffled inputs reproduce ascending fits exactly, with and
  without uncertainty weights. Tests verify all input arrays remain unchanged.
  A full block read/reduce/fit test also preserves the probe axis and raw/reduced
  data. An independent objective calculation checks that repeated-frequency
  observations all contribute to S21.
- Reference tune 131289 still matches all **34 sweep arrays** and **30 fit
  columns** exactly, excluding `fit_seconds`, with all **633 tones** retained.
  The local result is `build-native/probe-contract-reference.json`.
- Slides 9 and 10 were rebuilt and visually inspected at desktop/laptop sizes
  and in PDF. All **27** slide bounds and navigation checks pass, with no console
  errors or external requests.

This adds no new performance measurement; the earlier timing evidence remains
specific to its cited revisions.

A subsequent slide consistency check removed a stale grouping sentence from
slide 13. The HTML and PDF were rebuilt; slide 13 was visually checked at both
browser sizes and in PDF. All 27 slide bounds and navigation checks still pass.
The API slides continue to describe the implemented interface; the agreed
acquisition/block-data API redesign remains pending.

## Acquisition and block-data API — October 6, 2026

The previously pending API redesign is now implemented in the working tree:

- `ToltecAcquisition` is the opened file context. `BlockIdentify` returns
  `BlockIndex` directly, with its completion/coverage/packet state in `.status`.
- `read_block`/`read_blocks` returns owned `BlockData`, binding selected raw
  arrays and identities to the original tables. `SweepReduce{}(raw)` derives
  frequencies from the axes and always produces per-probe scatter. No caller
  reconstructs a tone matrix or supplies selection in reducer configuration.
- `TimestreamReduce(config)(raw, solver)` checks data kind and channel identity.
  `SweepConfig`, `FitConfig` and `SolveConfig` replace the standalone `*Job`
  records; YAML uses `kids.reduce/1`. The numerical/file output schemas and
  legacy Citlali integration remain unchanged.
- The [API reference](block-data-api.md) specifies ownership, source-generation
  validation across refresh, explicit array-copy behavior in the Python
  constructor, and the remaining low-level array functions.

Validation:

- Native Release CTest: **68/68**. Python-enabled CTest: **69/69**, including
  ownership, conversion and shared-fixture binding tests. New native cases cover
  selected channels, unchanged axes/status, partial dwell rejection, stale or
  foreign index rejection (including unchanged file extent), data ownership
  after refresh, and timestream kind/model-channel checks.
- Installed Python parity: **13/13**, against the sibling Tolteca working tree
  at `d2796ea` plus its in-progress edits. That peer now stores `n_sweepsteps` in
  block rows; the adapter explicitly compares it with native
  `sweep_coverage.expected_probes`. Shared axis fields/units and reduced arrays
  are still checked directly. This representation difference is recorded in
  the conformance document; full Python status/fitter/solve parity is not claimed.
- Installed reduction, fitting and acquisition-profiler consumers build.
  Displayed C++ sweep/solve examples run on complete and first-sweep-only tune
  files. Displayed CLI status/fit and YAML solve examples pass.
- The [before/after comparison](benchmarks/block-data-api/README.md) matches
  **34 sweep arrays, 30 fit columns, and 43 solve arrays** exactly. Seven
  alternating warm-cache invocations show median sweep **32.945 → 33.262 ms**,
  fit **702.444 → 702.463 ms**, and solve **98.438 → 89.073 ms**. The report
  records baseline provenance and limits; these are not acquisition-host or
  thirteen-process measurements.
- Slides 2–6, 9, 11, 13, 18, 22 and 25–27 were refreshed and visually inspected
  at desktop/laptop sizes and in PDF. All 27 slide bounds, offline operation and
  navigation checks pass, with no console errors or external requests.

The Python workspace was inspected but not edited. Its optional-uncertainty
cleanup remains for that separate session. Runtime changes are limited to
Kidscpp; Tula and Tlaloc were not edited by this refactor.

## Borrowed block views — October 6, 2026

The ownership restriction described above is now removed from numerical input.
`BlockData` remains the owning file-read result; `BlockView` supplies borrowed
coordinates and Eigen sample views. Both sweep and timestream operations share
one implementation through `BlockView`. No model arithmetic, output schema or
GrPPI execution policy changed.

The Python `BlockView` wrapper copies coordinate records and retains the input
ndarray handles without copying I/Q/time. This follows nanobind's documented
[reference-counted ndarray ownership and conversion controls](https://nanobind.readthedocs.io/en/latest/ndarray.html#passing-arrays-within-c-code),
also checked against the locally installed headers. Dtype/layout conversions
remain explicit. Retaining owners does not permit resizing their buffers while
a view exists or concurrent writes during computation. `BlockData(...)` remains
the explicit copying choice for resident arrays.

Validation on `v3.x` at `3de7271` plus the current uncommitted work:

- Native Release CTest: **69/69**. Python-enabled CTest: **70/70**, including
  **27** Python contract cases. Tests verify native storage pointers, NumPy
  shared memory including nonzero-offset slices, read-only inputs/properties,
  owner retention and eventual release after garbage collection, empty input,
  explicit conversion requirements, shared selection/shape validation, and
  sequential/threaded timestream agreement between owned and borrowed inputs.
- Installed Python parity: **13/13**, against the sibling working tree at
  `d2796ea`. The real tune's two blocks also compare owned and borrowed sweep
  outputs exactly. Existing NumPy/netCDF4 deprecation warnings remain.
- Displayed C++ and CLI/YAML examples compile and run against the installed
  native build, including the first-sweep-only tune with an unused header slot.
- Slides 13 and 16 were rebuilt and visually inspected at desktop/laptop sizes
  and in PDF. All 27 slide bounds, offline loading, navigation and presenter
  checks pass, with no console errors or external requests.

Logs: `/tmp/kids-block-view-native-tests.log`,
`/tmp/kids-block-view-tests.log`, `/tmp/kids-block-view-parity.log`,
`/tmp/kids-block-view-slide-examples.log`, and
`/tmp/kids-block-view-slides-check.log`. This proves the borrowed-buffer and
scientific-result contracts, not an end-to-end timing improvement. The previous
CLI benchmark remains specific to its recorded revisions. The independent
Tolteca implementation was not modified.

## Underscore CLI options — October 6, 2026

Multiword options now use underscore spelling (`--probe_output`, `--block_output`,
`--chan_output`, `--model_params`, `--log_level`, etc.), matching the requested
Tolteca/Tollan convention. Hyphenated forms remain explicit compatibility aliases.
The current guides, CLI tests, native comparison scripts and slide 27 use the
canonical names. Historical benchmark commands retain their recorded spelling.

Native Release CTest passes **70/70**, Python-enabled CTest **71/71**, and installed
Python parity **13/13**. The CLI checks exercise underscore spelling and compare
all three ECSV axis tables byte-for-byte against the hyphenated aliases. The
displayed C++/CLI/YAML examples compile and run; the acquisition profiling
consumer builds against the installed API. Slide 27 was inspected at both
browser sizes and in PDF; all 27 slide bounds, offline and navigation checks pass.
Logs are `/tmp/kids-underscore-{native-tests,python-tests,parity,slide-examples,slides-check}.log`.

## Committed acquisition benchmark — October 6, 2026

The API, scientific-contract corrections, bindings and underscore CLI were
committed as **`6875806`** on `v3.x`. The native Release installation was rebuilt
with that clean revision embedded before measurement. The
[comparison report](benchmarks/acquisition-13/legacy-v3-6875806-macos.md) and
[raw measurements](benchmarks/acquisition-13/legacy-v3-6875806-macos.json) compare
the actual legacy executable, current CLI and an installed production-API
profiling consumer. No builds, tests or slide rendering ran during timing.

- Thirteen distinct inputs contain **6,015 channels**. Input order and fit flags
  match legacy; maximum handoff-frequency difference is **0.177204 Hz**. Every
  timed output is checked against its sequential reference. Input hashes remain
  unchanged. This is 11 represented ROACHs, not a complete 13-ROACH observation.
- Three warm-cache repetitions give median thirteen-process completion of
  **1.127 s** (legacy), **0.979 s** (v3, one worker), and **0.806 s** (v3, two
  workers). Maximum process RSS is **38.9 / 46.0 / 46.5 MiB**, respectively.
  Overlapping one-worker timing ranges and dependency-stack differences limit
  causal/performance claims. The default worker count is unchanged.
- During native one-worker bursts, median fitting is **518.8 ms** per process,
  while open/identify/read/reduce stage medians sum to **18.2 ms**. Fitting is the
  next profiling target; no scientific tuning or kernel optimization was added.
- The [Python handoff](python-parity-handoff.md) collects the stable contract,
  optional borrowed-buffer API, existing parity gate and remaining independent
  Python comparisons. The Python repository was not changed.
- Slide 24 now shows this measured comparison. It was visually checked at
  desktop/laptop sizes and in PDF; all 27 bounds, offline/navigation/presenter
  checks pass. The CLI examples on slide 27 remain verified with underscore
  spelling. Logs: `/tmp/kids-acquisition-comparison.log` and
  `/tmp/kids-acquisition-slides-check.log`.
