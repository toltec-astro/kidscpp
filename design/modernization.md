# Kidscpp modernization proposal

Implementation update, October 5, 2026: the [native implementation and Python
handoff](native-implementation.md) records the new reduction APIs, standalone
CLI, explicit calibration and validated file workflows. The audit below describes
the original baseline and longer-term work; it is not the current implementation
status for items addressed by that update.

Research and source audit dated October 4, 2026. Kidscpp should be a standalone scientific reduction tool **and** a reusable C++ library, with clear typed interfaces for timestreams and sweeps. The merged implementation currently provides timestream processing; it is the starting point, not the limit of the product.

Retain Eigen, GrPPI, scientific model specialization, and C++ YAML/ECSV/NetCDF support. Restore a supported CLI. Make calibration selection explicit, isolate file/configuration handling from numerical operations, and simplify unnecessary ownership/metadata machinery. Preserve critical CRTP/static dispatch for data kinds and models. Keep the placement of the nonlinear fitter open: shared model semantics and sweep ingestion must remain useful whether optimization runs in C++ or Python.

The proposed first deliverable is an end-to-end standalone timestream path using an explicit calibration source, backed by the same API used by Tolteca and Citlali. Sweep fitting also lies on the acquisition critical path before timestream taking: measure invocation and calibration-readiness latency in the initial work, not only post-acquisition throughput. Optimization follows independent numerical validation. See the [GrPPI assessment](grppi-assessment.md) for the paper review, complete public-pattern inventory, alternative comparison, and retention decision.

## Baseline and evidence

The local `v3.x` branch was fast-forwarded from `2ae77e9` to `498ece1113001ae2d42d96d9fc29152aea3eaaef`, incorporating all eight commits from `v3.x_spack`. The trees were verified identical after the merge. A subsequent `git ls-remote` confirmed those are still the remote `v3.x` and `v3.x_spack` tips respectively. No remote push was performed. The package version remains 3.1.0; its immutable release recipe still selects `06b3130ba7f6f96b509011c5855f635f76a25087`.

This is a source audit and implementation proposal, not a completed rewrite. Two bounded experiments below check the inverse algebra on synthetic inputs and inspect compiler vectorization. A subsequent [real-data timestream benchmark](benchmarks/timestream/README.md) compares xarray, NumPy, Python calling Eigen, and standalone Eigen with independent numerical checks and separate startup, ingestion, and resident-kernel clocks. The [sweep preparation benchmark](benchmarks/sweep_prepare/README.md) measures the actual Python reducer, an equivalent native numerical prototype, and bursts of 13 independent file jobs. These experiments do not execute the production solver/fitter or establish production acquisition-readiness speedup or compilation-time savings. The inspected latest local Darwin build is Release with `KIDS_BUILD_TESTS=OFF`, so its existence does not establish test coverage.

The audit covers all current Kidscpp headers and implementation units, its tests and packaging, the relevant Tula components and recipes, Citlali's `KidsDataProc`, Tolteca's Python sweep/reduction/checking/finding and timestream paths, and relevant local v2 invocation scripts. Repository evidence links below are local to this workspace. External links are primary project documentation consulted for this proposal. Candidate library capabilities do not establish which implementation will be fastest for TolTEC.

## Findings that determine the design

| Finding in the current code | Consequence and recommended action |
| --- | --- |
| `loadfitreport()` selects the first regex match, parses ECSV/ASCII, and is invoked by every solve. A caught `std::runtime_error` causes fallback to the embedded parameters. | The scientific input can change following a loading failure; repeated chunks redo preparation. Remove file resolution and parsing from the new solver API. See [solver.cpp](../src/kids/timestream/solver.cpp). |
| The model uses the last eleven rows of a labeled matrix in a fixed order. Only `f_in` is looked up by name. | A table with reordered or extra trailing columns can be misinterpreted. Decode named fields once, validate them, and construct typed calibration. |
| The solver uses the calibration table's `f_in`; the reader separately supplies `f_tone`. | Distinguish the actual observation probe frequency from calibration reference frequencies. Define and test how legacy `f_in` maps to the new contract; do not silently substitute it for the stream frequency. |
| The C++ reader always selects the first tone/model block, while Tolteca exposes block-specific models. | Add explicit block selection in the C++ I/O adapter or reject ambiguous input. Model-block selection is a correctness concern, not merely a file-discovery concern. |
| Both accumulation-length ratios divide integers before assignment to `double`. | Ratios below one become zero; nonintegral ratios truncate. Add numerical regression cases and fix before performance comparisons. Legacy observation-number normalization belongs in an adapter. |
| `TimeStreamSolverResult` stores a reference to the raw input. Citlali's `reduce_data_item()` returns it after that local input dies. | Returned results must own their required metadata or be explicit views with a documented lifetime. See [solver.h](../include/kids/timestream/solver.h) and [kidsproc.h](../../citlali/include/citlali/core/engine/kidsproc.h). |
| Empty input makes `chunksize` zero in the solve loop. | Define empty batches as valid no-ops, or reject them before entering the kernel. Current loop construction does not progress. |
| PSD uses a fixed segment length of 2048. Welch divides by the number of segments even when it is zero; invalid overlap can make the step nonpositive. | Validate PSD options, define the short-input policy, and separate PSD from solving. See [solver_psd.h](../include/kids/timestream/solver_psd.h). |
| A strided reader slice retains the original `fsmp`, which PSD consumes directly. | Carry original and effective sample cadence separately. Validate gap and stride semantics before spectral estimation. Sample selection is not an anti-alias filter. |
| Full-sized `its` and `qts` arrays are allocated and filled even when diagnostics are disabled, then discarded. Several additional block temporaries are materialized. | Fuse the I/Q-to-x/r kernel; retain intermediate arrays only when requested. Measure the effect on peak memory and throughput. |
| The WCS layer returns references to temporary Eigen row/column expression objects. `FrameBase` expects `frame_dimension`, but `Frame2D` declares `dimension`. | These are latent interface defects, not an argument against CRTP. Fix retained views, and replace general WCS machinery only where explicit time/frequency/tone coordinates serve both supported data kinds. See [wcs.h](../include/kids/core/wcs.h). |
| `data_out.wcs` is not populated; serialization retrieves time coordinates from the borrowed input instead. | Make ownership and coordinate attachment explicit in the adapter/result contract. |
| The writer creates 1024-character variables and passes a string's data pointer to a whole-variable write without padding. | Audit for reads past the string buffer; use explicit counts or initialized fixed-size storage. Include short-string serialization under memory checking. See [solverresult.cpp](../src/kids/timestream/solverresult.cpp). |
| Output is written one sample row at a time, with many metadata sync calls. | Add block hyperslab writes and deliberate flush boundaries after output correctness is established. |

These are findings from inspection; runtime reproducers should accompany fixes. They are not evidence that every production observation has been affected.

The current tests contain one four-sample, one-tone numerical solve, PSD shape/finite-value cases, generated metadata cases, and a conditional real reader case. Citlali's real-file test compares its wrapper with the same solver and treats paired NaNs as equal. It is useful for adapter parity, but cannot independently establish calibrated numerical correctness. See [solver test](../tests/test_solver.cpp), [reader test](../tests/test_toltec_timestream.cpp), and [Citlali integration test](../../citlali/tests/test_kidsproc.cpp).

## Calibration ownership and explicit inputs

The numerical reduction API should accept prepared numerical inputs. This restriction applies to numerical functions, not to the Kidscpp executable or its supported I/O library. It should have no `fitreportdir`, regex, file naming convention, ECSV parser, or implicit header fallback. Passing an explicit path is an improvement over a directory, but still belongs outside the solver.

Use the same path through the numerical core for both calibration origins:

1. The TolTEC reader exposes header model fields as an optional calibration candidate, independently from I/Q samples.
2. The Kidscpp CLI, Tolteca, or Citlali explicitly selects header calibration, an external calibration, or an explicitly constructed per-tone combination.
3. The caller supplies an exact artifact or explicit manifest mapping. Kidscpp provides supported C++ YAML/ECSV/NetCDF adapters; its CLI and Citlali can use them directly. Tolteca may prepare equivalent typed inputs through its own observation/product model. Parse calibration once per selected source/block, not once per data chunk.
4. The adapter validates and aligns channel identities. A Kidscpp preparation function validates the resulting array extents, numerical calibration, observation frequencies, and normalization, then owns the coefficients needed by the solver.
5. The caller reuses that immutable prepared object for all chunks with the same tone configuration and calibration validity interval.

A failed external calibration must be an error. Header fallback is permitted only as a caller-selected policy whose outcome is recorded. This preserves support for both origins without hiding selection inside numerical code.

The preparation contract must cover:

- **Model identity and schema:** initially implement the existing `S21WithGainLinTrend` inverse; retain an extensible, statically dispatched model contract and decode the eleven existing named parameters, with an explicit schema version. Preserve original parameters for provenance even where the current inverse formula does not consume them.
- **Tone alignment:** require an explicit mapping into stream column order. Prefer stable readout/channel identity. If legacy input has only positional identity, require the caller to assert that mapping and record it; frequency proximity alone must not silently establish identity. Reject duplicate or missing mappings unless a masking policy is explicit.
- **Frequency semantics:** pass actual probe frequencies in Hz, separately from `fp`, `fr`, and historical `f_in`. Validate the mapping and allowed operating range in the adapter/preparation step.
- **Normalization:** pass a finite, nonzero I/Q scale with a stated convention, for example `iq_in_calibration_units = iq_raw * iq_scale`. Permit per-tone scales for explicitly mixed sources. Convert accumulation lengths using floating-point arithmetic. Resolve historical observation/master rules before calling the core.
- **Validity:** require matching tone count, units, model, and calibration applicability. Reprepare on retuning or calibration change; split a chunk at a validity boundary.
- **Invalid values:** reject structural/model errors at preparation. Define per-tone and per-sample invalid masks for flagged detectors, nonfinite input, and singular denominators. Do not silently clamp singular values or force invalid samples to zero.
- **Provenance:** the caller records source kind, selected artifact identity, schema, tone mapping, normalization, and policy version. Header calibration includes the raw file and selected model block identity. A mixed calibration records origin per tone.

Citlali currently duplicates directory discovery in `load_fit_report()` as well as supplying `fitreportdir` to Kidscpp. Migrate both routes together so its fitted-property tables and timestream solution use the same selected calibration. Tolteca's inspected [timestream entry point](../../../python/tolteca/src/tolteca_kids/timestream_reduce.py) already owns acquisition/block selection and a Python spectral workflow; add a numerical backend there without reproducing its xarray/DataTree hierarchy in C++.

More specifically, Tolteca's [`get_model_params()`](../../../python/tolteca/src/tolteca_datamodels/toltec/kids/core.py) validates unique parameter names and channel dimensions, selects a model block, and preserves original channel IDs. Its [channel/model tests](../../../python/tolteca/tests/tolteca_datamodels/toltec/test_channel_models.py) cover selections such as `[10, 0, 5]`, lazy model projection, and serialization. Reuse that input contract. Load and convert the small calibration once; retain lazy/chunked handling for the large sample arrays. Recorded model columns intentionally have no inferred units, so normalization needs an explicit schema-aware adapter. Do not infer Hz or gain conventions from missing unit metadata.

The initial migration should select one complete calibration per readout/block. Per-tone mixtures can later use an explicit mapping table with a source for every selected channel; reject overlaps and omissions. This does not require directory discovery in either the solver or the CLI.

## Scientific data model and static dispatch

See the [shared preparation design](shared-preparation-core.md) for the native
acquisition index, probe-axis projection, sweep plan, and thin Python binding.
The [conformance design](cross-language-conformance.md) keeps separate NumPy
and Eigen implementations, using a shared scientific contract and superbuild
tests. Isolate Tolteca's array functions from xarray/DataTree/Astropy adapters
and diagnostics, without adding a mandatory compiled extension. Kidscpp uses
Eigen reductions directly, retains model/kind specialization, and composes
work through GrPPI. Shared compiled-core experiments remain documented but
are not the selected architecture. Optional bindings can be considered for
specific measured needs; they are not prerequisites for independent installation.

For this separation, Python performance is not a design constraint. Its
low-level functions should be isolated for unit tests, conformance and
maintenance, while preserving the current high-level APIs. Native acquisition
latency and throughput remain Kidscpp acceptance criteria.

Preserve distinct timestream and sweep semantics, while simplifying their storage and metadata. The current two timestream kinds do not justify removing a typed family that will also support sweeps. Conversely, restoring sweeps does not require restoring the removed detector-finding graph.

| Current structure | Proposed role |
| --- | --- |
| `KidsData<kind>` and `KidsDataBase<kind>` | Retain meaningful kind tags/traits and named aliases for raw timestream, solved timestream, and sweep payloads. Use a small CRTP facade where common typed operations benefit from it; compose storage and coordinates instead of deep inheritance. |
| `TimeStreamFrame`, `Axis`, `NDData`, `EigenData`, `LabelMapper` | Keep readable `time`, `frequency`, and `tones` semantics. Use explicit coordinate objects and Eigen owners/views. Retain useful generic accessors; remove unused arbitrary dimension and label dispatch from the numerical path. |
| `ToneAxis` containing heterogeneous labeled rows | Separate `ToneLayout` from typed `ModelParameters<Model>`. ECSV keeps rich column metadata at ingestion; solve code accesses named fields or prepared arrays. |
| `TimeAxis` with six integer fields | Preserve packet/time fields in a TolTEC-specific structure. Carry absolute time, effective cadence, gaps, and sample selection explicitly. |
| `FlatConfig` for numerical behavior and model parameters | Parse into typed `SolveOptions`, `PsdOptions`, `FitOptions`, and calibration. Rich metadata/configuration remains supported in the workflow layer. |
| Six model enum names, one current inverse implementation | A capability registry reports which models support evaluation, inversion, or fitting. Reject unsupported operations; do not pretend every enum has an inverse. |
| Result borrowing input and implementing writing/plotting | An owning result with coordinates/provenance, or an explicitly scoped view. Writers consume results through separate functions. |

A timestream uses a time axis and probe frequencies valid over a calibration interval. A sweep uses an explicit frequency grid, potentially different per tone and sample, complex response, and optional uncertainty/masks. Represent these differences in types. Do not feed a sweep through the fixed-frequency timestream preparation function. Common model evaluation, normalization, channel identity, and validation can be shared; operations and their preconditions remain distinct.

Use Eigen matrices/arrays as the default scientific storage, including zero-copy `Eigen::Map`/`Ref` adapters where their stride constraints fit. Materialize long-lived expressions deliberately. A small rank-two buffer view is useful for Python/compiled boundaries, but introducing mdspan everywhere or replacing Eigen is not a modernization prerequisite. If mdspan materially improves a boundary, use a single configured [mdspan provider](https://github.com/kokkos/mdspan), consistently exported to consumers.

Illustrative API shape (not implemented headers):

```cpp
// Data-kind aliases retain static semantics and own coordinates separately.
using RawTimestream = Data<TimestreamTag, IqStorage>;
using Sweep = Data<SweepTag, ComplexResponseStorage>;

// ModelBase<Derived> supplies shared typed operations via static dispatch.
// Model evaluation remains scalar-generic, including autodiff scalar types.
struct S21GainTrend : ModelBase<S21GainTrend> { /* ... */ };

template<class Model> class ModelParameters;
template<class Model> class PreparedTimestream;

auto prepare_timestream(
    const ModelParameters<S21GainTrend>& params,
    const ToneLayout& tones, const IqNormalization& normalization)
    -> std::expected<PreparedTimestream<S21GainTrend>, CalibrationError>;

// Compiled overload for this supported model/layout; templated scientific
// extension points remain available to C++ model implementations.
auto solve_into(const PreparedTimestream<S21GainTrend>& prepared,
                IqView input, XrView output, const SolveOptions& options)
    -> std::expected<SolveSummary, SolveError>;
```

`ModelParameters<S21GainTrend>` contains named `fp`, `Qr`, `Qc`, `fr`, asymmetry, complex gain, slope, and intercept fields with defined units. `PreparedTimestream<Model>` owns derived coefficient arrays and records which ordered tone layout they apply to. It never retains spans into a temporary fit table. Large numerical storage can use a structure of arrays without making the preparation API unreadable.

The numerical API cannot infer channel identity from equally sized anonymous buffers. Its caller must bind the prepared object to the ordered layout and invalidate it after reorder, retune, channel selection, normalization, or calibration change. Dimension checks do not detect the wrong calibration. Test the adapters' identity alignment separately from the kernel's numerical invariants.

`solve_into` borrows buffers for one synchronous call. Require matching extents and initially prohibit overlapping inputs/outputs or overlapping x/r outputs. A convenience `solve()` allocates an owning output and calls the same implementation. Asynchronous GrPPI stages carry owning blocks or handles retaining their owners until completion. A result must not borrow a local raw block that dies when a worker returns.

Default numerical precision is double. Timestream storage initially follows the existing row-major/sample-major layout; sweep fitting may benefit from contiguous samples within each tone. Keep layout explicit and benchmark both access patterns rather than impose one physical layout on all scientific operations. Support validated strides, dispatch outside the inner loop, and make any packing/copying visible. Use wide sample indices and overflow checks.

Invalid model/shape/unit errors fail preparation. Invalid samples produce defined flags/NaNs and counts, not exceptions inside each numerical operation. Define whether validation failures leave output untouched. The simplest fused timestream kernel needs no scratch workspace; add reusable workspaces only for algorithms that actually need them, such as PSD, sweep residuals, or packing.

## Where CRTP and compiled code belong

Retain CRTP where it provides shared scientific operations over statically known derived types. Keep model evaluation and residual construction scalar-generic, so the same equations work for doubles and automatic differentiation. The [legacy model](../../refs/kidscpp/include/kids/sweep/model.h) already has this useful property, although it includes the Ceres fitting wrapper directly. Separate those equations from optimizer setup. Ceres's [autodiff cost function](https://github.com/ceres-solver/ceres-solver/blob/master/include/ceres/autodiff_cost_function.h) uses a templated functor; a double-only replacement would close off this path.

| Boundary | Dispatch and ownership choice |
| --- | --- |
| Model evaluation, residual/Jacobian construction, kind-specific reduction | CRTP/traits and constrained templates; no virtual or `std::function` call per sample/residual. |
| Layout and diagnostics specialization | Small supported template set, selected once per batch. Validate generated code rather than assume templating is faster. |
| Standard packaged model/layout combinations | Compile explicit instantiations or thin concrete overloads into the library; avoid repeating full implementations in every application. Keep extension templates available where needed. |
| Selecting file format, model name, command, or calibration source | Ordinary functions, enums/variants, or type erasure at the job/block boundary. One dispatch per block does not justify pervasive CRTP. |
| GrPPI pattern composition | Preserve its generic pattern interface and static callable types. Runtime execution-policy selection remains useful; dispatch cost is outside sample arithmetic. |
| Metadata, provenance, file handles, ownership | Concrete structures, composition, and RAII. They need clear lifetimes rather than numerical static polymorphism. |

Audit each existing CRTP layer for a concrete consumer or invariant. For example, `LabelMapper` remains useful in ECSV ingestion even if it leaves the inner reduction model. Fix references to temporary Eigen row/column expressions and constrain valid data-kind operations. Do not confuse `KidsData<kind>` specialization with CRTP, or use a blanket inheritance removal as a performance claim. [Eigen's expression pitfalls](https://libeigen.gitlab.io/eigen/docs-5.0/TopicPitfalls.html) and the [C++ Core Guidelines](https://isocpp.github.io/CppCoreGuidelines/CppCoreGuidelines) support explicit lifetime and ownership contracts.

The fitter decision remains open, with acquisition latency and process isolation as explicit acceptance criteria. The user has clarified that acquisition launches **13 independent Kidscpp jobs**, one per ROACH/file, at roughly the same time. Preserve that baseline and retain/restore a native raw-sweep reduction and fitting path for comparison. A persistent Python RPC service is not the proposed replacement. Tolteca already supplies sweep reduction, checking, finding, and diagnostic integration; preserve those APIs. A batched in-process native fit can borrow the reduced NumPy arrays within each Python job, while retaining critical CRTP specialization, but a separately launched executable cannot directly borrow another process's heap. Compare 13 native jobs against 13 independent Python jobs with native fitting, including reduction/startup/required checks and all-readout readiness. Resident Python is a useful additional scenario, not the assumed acquisition lifecycle. No fitter winner or permanent Ceres decision has been measured.

Separate Python startup, CLI/process or IPC invocation, array preparation/copying, optimizer setup, repeated callbacks, numerical work, and result/diagnostic handoff. A Python-facing API does not require a Python residual loop; a native executable does not eliminate process or file overhead. Compare equivalent scientific work and required checks, including the legacy D21 initialization and S21 fit passes where applicable. No automatic restoration of detector finding in C++ is implied.

The [acquisition fitting assessment](acquisition-fitting.md) documents the current Python call paths, candidate architectures, diagnostic contract, and benchmark protocol. Measure time from required sweep data availability to accepted calibration ready for acquisition, separately from full diagnostic completion. Required quality checks stay in that first interval; only work that the acquisition contract permits may be deferred. Measure cold, first-call, and warm paths, tail latency, all-readout readiness, fit quality, and failure behavior. Establish the actual latency budget and deployed caller lifecycle before choosing the implementation.

The preparation measurements now support restoring a native raw-sweep path: fresh single-file preparation was 1,997 ms with the current Python entry path versus 28.2 ms native, and a 13-file concurrency probe completed in 3,507 ms versus 64.0 ms. All 10,535,040 compared numerical values matched exactly. Python imports dominated startup; repeated xarray metadata updates/alignment also contributed to the reducer. The native prototype does less metadata work and uses contiguous step groups, and the corpus substitutes two additional ROACH-0 files for missing ROACHs 5 and 10. Treat this as evidence to remove mandatory Python preparation from the acquisition critical path, not as a full-fitting or production speedup. The embedded array API remains useful for Python-owned workflows.

## Standalone CLI and scientific I/O

The default standalone distribution must include YAML configuration, ECSV calibration ingestion/export, and NetCDF observation/product I/O. Modular dependencies let embedded users select components; they do not make these formats incidental or temporary product features. The executable is another caller of the shared library and does not require Tolteca or a Python interpreter.

Use [CLI11](https://github.com/CLIUtils/CLI11) for the new executable unless an implementation spike reveals a concrete compatibility advantage in keeping Tula/clipp. Its subcommands, validators, help, and scientific-computing origins are a good fit. Parse YAML with yaml-cpp into a typed job object; CLI11's standard [configuration converter](https://cliutils.github.io/CLI11/class_c_l_i_1_1_config_base.html) is for INI/TOML, not a YAML parser. CLI option parsing and YAML schema validation should feed the same typed validation routines.

Proposed commands, explicitly a future interface:

```sh
kidscpp inspect observation.nc
kidscpp validate reduction.yaml
kidscpp reduce timestream observation.nc --calibration header --output solved.nc
kidscpp reduce timestream observation.nc --calibration-file fit.ecsv --output solved.nc
kidscpp reduce --config reduction.yaml
```

`inspect` reports data kind, blocks, channels, available header calibration, cadence, and supported operations. `validate` resolves exact references and checks the selected channel/model association before processing sample payloads. `reduce timestream` is the first complete operation. Add sweep inspection/ingestion and typed model operations without falsely advertising a working nonlinear fit command. Expose `fit sweep` only when a fitter implementation is selected and available; capability reporting must distinguish supported data kinds from available algorithms.

A proposed manifest for multiple readouts or calibration intervals is explicit:

```yaml
schema: kidscpp.reduce/v1
operation: reduce_timestream
inputs:
  - id: readout-0-block-0
    path: observation.nc
    block: 0
    sample_slice: {start: 0, stop: 100000, step: 1}
    calibration:
      source: ecsv
      path: calibration.ecsv
      schema: toltec.s21_gain_lintrend/v1
      align_by: channel_id
      fallback: error
    output: solved.nc
execution:
  backend: omp
  threads: 8
  chunk_samples: 8192
```

These values illustrate structure; they are not tuned defaults. `stop` is exclusive. Paths inside a manifest resolve relative to that manifest; direct CLI paths resolve relative to the working directory. For header calibration, use `source: header` and an explicit model block when ambiguous. For exact per-channel reports, add a mapping table assigning each channel to an exact artifact/row; do not implement a glob heuristic. Validate each input has exactly one selected calibration source unless an explicit fallback/mixing policy is supplied. Unsupported execution policies fail with the available policies listed.

Precedence is built-in defaults, then YAML, then explicitly supplied CLI options. Omitted flags must not overwrite YAML values. Reject unknown scientific keys and duplicate/conflicting source specifications. A resolved configuration/provenance record accompanies outputs. Preserve actionable filename/row/column errors. Provide stable nonzero statuses for invalid inputs and runtime failure, progress on stderr, and machine-readable inspection when requested. Do not replace an existing output without an explicit overwrite choice.

| Format | Supported responsibility | Required validation |
| --- | --- | --- |
| YAML | Job/configuration manifest; optional explicitly versioned small inline parameter records | Schema version, typed values, unknown/duplicate keys, source exclusivity, relative-path resolution, deterministic precedence. Parse once. |
| ECSV | Named calibration tables, channel mappings, fit summaries and small diagnostic tables | Header/datatype/units, column identity, exact integer channel IDs, masks, model/schema identity, required fields, extra columns, and stable ordering. |
| NetCDF | Raw timestream and sweep ingestion; chunked solved products with coordinates, masks, calibration provenance, and effective cadence | Observation kind, dimensions, block selection, sample/channel slices, metadata ownership, bulk hyperslabs, safe strings, and read-back equivalence. |

Retain Tula's ECSV implementation as the starting point. It already parses headers and typed columns backed by Eigen, with tests for the header-to-CSV handoff. ECSV is a scientific table format, not just numeric CSV: the [Astropy documentation](https://docs.astropy.org/en/stable/io/ascii/ecsv.html) includes datatype/unit metadata, masks, multidimensional columns, and serialized mixins. Define a supported scalar calibration-table profile first, and reject unsupported required fields rather than silently flatten them. Preserve recognized provenance and additional columns for round trips. Test Astropy-to-C++ and C++-to-Astropy interoperability, quoted strings and delimiters, masked numeric fields, reordered columns/channels, integer identifiers, and a legacy fit-report fixture.

There is a concrete parser concern to audit: [Tula's header validator](../../tula/include/tula/ecsv/hdr.h) splits the CSV column-name line on the delimiter without CSV quote handling. Use the same tokenization semantics as the row parser or reject unsupported names clearly. The [typed table](../../tula/include/tula/ecsv/table.h) also contains borrowed header/column references; loading APIs must retain their owners. Existing tests establish selected behavior, not complete ECSV conformance.

The I/O adapters load calibration once and stream bounded data chunks. A GrPPI workflow can compose reading, a reduction farm, optional diagnostics, and writing. NetCDF access requires serialization across reader and writer calls using the chosen C-based library: merely putting read and write in different serial stages does not prevent those stages from running concurrently. Use one I/O service or a shared synchronization boundary, and move buffers through compute workers without retaining file-backed temporaries. Define ordered writes or explicit indexed hyperslabs, bounded in-flight memory, failure propagation, and incomplete-output handling before enabling concurrency.

## Dependency audit and recommendations

Versions below come from repository recipes and the checked-in `2026.08-rc1/unity-gcc14` Spack lock, not every installed machine. The current Kidscpp target requests Tula core, logging, ECSV, Eigen, NetCDF, enums, and GrPPI. ECSV pulls YAML and CSV parsing; GrPPI pulls enum/performance helpers. See [CMakeLists](../CMakeLists.txt), [Kidscpp recipe](../spack_repo/toltec/kidscpp/packages/kidscpp/package.py), and [Tula recipe](../../tula/spack_repo/toltec/tula/packages/tula/package.py).

| Area and current dependency | Recommendation | Reason and adoption gate |
| --- | --- | --- |
| Eigen 3.4.0 via `tula-eigen3` | Retain as the scientific array/linear-algebra foundation. Evaluate a coordinated Eigen 5 upgrade. | [Eigen 5](https://libeigen.gitlab.io/news/eigen_5.0.0_released/) is a released major series. Validate Tula, Citlali, Ceres, alignment, expressions, and numeric behavior together. A fused inverse kernel may use ordinary loops inside this design. |
| CRTP/traits/data helpers | Retain meaningful model/kind specialization; simplify unused WCS/ownership layers. | Audit actual instantiations for timestream and sweep use. Do not remove useful label/table helpers globally because the hot loop does not need them. |
| GrPPI fork 2020.06.11 | Retain its uniform pattern interface; audit and modernize the fork/backend integration. | No reviewed candidate establishes complete feature and backend-contract parity. See [assessment](grppi-assessment.md). Tula/Citlali compatibility is a gate. |
| OpenMP via Tula | Retain as a GrPPI backend. Benchmark native and optional oneTBB backend compatibility. | [OpenMP 6.0](https://www.openmp.org/specifications/) is published; use tested compiler/runtime features. Direct pragmas are not a replacement for the pattern abstraction. |
| `unsupported/Eigen/FFT` | Preserve PSD functionality in a spectral component. Compare the current adapter, pocketfft, and FFTW. | [pocketfft](https://github.com/mreineck/pocketfft) supports strided real transforms and optional threading; its plan cache is disabled by default. [FFTW](https://www.fftw.org/faq/section1.html) is an established alternative. Select on accuracy, reuse, layout, throughput, packaging, and licensing. |
| Ceres 2.2.0 in the full deployment lock/Tula fitting | Keep as the preferred existing C++ fitting option pending the fitter-placement decision. | Model/residual templates must be optimizer-independent. Do not introduce another optimizer or silently move fitting to Python as part of cleanup. |
| Tula/clipp fork for legacy CLI | Prefer CLI11 for the new executable; keep existing clipp consumers unchanged during migration. | [CLI11](https://github.com/CLIUtils/CLI11) provides a mature command API. [Boost.Program_options](https://www.boost.org/doc/libs/latest/doc/html/program_options.html) is another established option, but adds little advantage for this focused new CLI. Verify help, options, errors, and package availability in a small integration first. |
| yaml-cpp 0.8.0 | Retain for supported configuration and ECSV headers. | [yaml-cpp](https://github.com/jbeder/yaml-cpp) integrates with current Tula nodes/conversions. [rapidyaml](https://github.com/biojppm/rapidyaml) is a performance candidate only if measured parsing cost warrants the node/lifetime migration. Calibration parsing should not recur per chunk. |
| CSV-parser fork 2020.06.12 | Retain behind Tula ECSV initially; inventory its patches before upgrading or replacing. | Evaluate maintained parsers such as [csv-parser](https://github.com/vincentlaucsb/csv-parser), but require ECSV delimiter/quoting/mask/stream-position conformance. A generic CSV benchmark cannot establish ECSV correctness; this candidate is not assumed to be the fork's upstream. |
| fmt 9.1.0 and spdlog 1.12.0 | Retain and upgrade as a tested pair. | [fmt](https://fmt.dev/latest/) and [spdlog](https://github.com/gabime/spdlog) serve diagnostics/CLI well. Verify Tula formatters and one consistent external-fmt mode; avoid formatting/progress work inside hot sample loops. |
| Meta-enum 2020.06.15, bitmask 2019.02.19 | Retain where Tula/GrPPI configuration uses them; prefer ordinary enums for new local choices. | Audit each fork's patches, support, and need. Removing these globally would expand the migration without improving numerical behavior. No new reflection library needed. |
| NetCDF-C++4 4.3.1 | Retain behind a supported C++ I/O component. | [Upstream releases](https://github.com/Unidata/netcdf-cxx4/releases) show the older wrapper release. A direct NetCDF-C RAII adapter is possible, but bulk I/O and correctness have higher value than replacement for age alone. |
| NetCDF-C/HDF5 closure | Retain and inventory actual providers/features. | The inspected lock marks C++ NetCDF external and does not establish every underlying version. Record linked libraries, compression/chunking support, and thread behavior in reproducible builds. |
| Tula/TulaCMake | Retain componentized scientific infrastructure and reproducible packaging. | Reuse ECSV, Eigen, logging, GrPPI and optional fitting. Improve boundaries and include fanout instead of building a parallel utility stack. |
| GoogleTest 1.14.0 | Retain; add Google Benchmark for development. | Improve numerical/I/O/pattern coverage. [Google Benchmark](https://github.com/google/benchmark/blob/main/docs/user_guide.md) provides repetitions and machine-readable output; no test-framework migration required. |
| New Python binding | Compare nanobind with pybind11; prefer nanobind for a thin new array boundary unless packaging favors pybind11. | [nanobind](https://nanobind.readthedocs.io/en/latest/ndarray.html) and [pybind11](https://pybind11.readthedocs.io/en/stable/advanced/pycpp/numpy.html) support buffer/NumPy interoperability. Check ownership, layout, copying, and actual build costs. |

Ceres, clipp, CFITSIO, and FFTW in the full deployment lock are not all direct dependencies of the current trimmed Kidscpp target. Restoring CLI or fitting changes that closure deliberately. Upgrading dependencies, changing scientific equations, and reorganizing the data model should be separate reviewable changes.

For each pinned fork, record upstream ancestry, local patches, reason for the fork, license, supported compiler/backend matrix, and an owner for maintenance. Pin tested immutable releases/commits. Rebuild related Eigen consumers consistently across a major-version upgrade. Verify the [spdlog external-fmt configuration](https://github.com/gabime/spdlog/wiki/FAQ) across the stack. Current dependency age is a reason to audit, not evidence that an untested replacement is superior.

### Alternatives worth tracking

- [Highway](https://github.com/google/highway) is the preferred explicit-SIMD experiment if runtime CPU dispatch is needed for portable binaries. [xsimd](https://github.com/xtensor-stack/xsimd) is another credible SIMD layer, especially for array-style kernels. Compare either with compiler vectorization before adding a dependency; pick at most one.
- [xtensor](https://github.com/xtensor-stack/xtensor) offers multidimensional broadcasting and lazy array expressions. That is useful functionality, but adopting it here would replace one general expression/data framework with another while Eigen already serves the scientific workload. Require a concrete semantic or performance benefit before adopting a second array framework.
- [Kokkos](https://github.com/kokkos/kokkos) is a credible execution/memory portability framework if a concrete GPU workload emerges. The separate mdspan implementation does not commit us to that framework. CPU-to-GPU transfer and pipeline residency must be included in any GPU evaluation.
- [NVIDIA stdexec](https://github.com/NVIDIA/stdexec) explicitly describes its API as experimental. Sender/receiver composition may help a future asynchronous caller pipeline; it does not by itself supply GrPPI's full set of data and stream patterns or interchangeable backends.

## C++ standard and build policy

Retain C++23 as the supported baseline and add a C++26 evaluation lane. The stack already requests C++23. Use `std::span`, constrained helpers where needed, `std::expected` for preparation/validation errors, `std::optional` for optional products, ordinary enums, and RAII. Use standard algorithms/ranges when they improve clarity; a clear indexed hot loop is entirely appropriate.

Feature availability is a compiler **and standard-library** question. The [libstdc++ status table](https://gcc.gnu.org/onlinedocs/libstdc++/manual/status.html) lists `mdspan` support starting in 16.1; the [libc++ C++23 table](https://libcxx.llvm.org/Status/Cxx23.html) records its support in the LLVM 18 era. GCC 14 therefore needs a compatibility provider. Clang using libstdc++ inherits the latter library's availability. Configure compile/link probes for the selected provider and for required `expected` operations.

Treat C++26 SIMD, execution, reflection, and contracts as evaluated options rather than baseline requirements. The [libc++ C++26 status table](https://libcxx.llvm.org/Status/Cxx26.html) still shows gaps for SIMD/execution work. Adopt these features only where they improve a supported operation; they do not replace the scientific stack or the uniform pattern interface.

Keep heavy implementation details private and explicitly instantiate supported kernel families where practical; retain scalar-generic model/CRTP extension headers. Measure public-header parsing, clean build time, incremental consumer rebuild time, compiler memory, and binary size. Explicit instantiation and link-time optimization are targeted tools if measurements justify them. Modules may be investigated after dependency isolation; they do not repair an overgeneral public API. Keep public C++23 requirements explicit when removing Tula's transitive compile features.

## Performance work and proof

The first optimization candidate is reducing memory traffic. Presently the solve creates full x/r and transformed I/Q matrices, plus block temporaries. For diagnostics disabled, a fused loop should load I/Q, apply prepared per-tone coefficients, and store x/r. The ideal main-array traffic is approximately 32 bytes per sample-tone pair for double precision, excluding coefficients, masks, cache effects, and write allocation. This is a lower-bound model, not a measured bandwidth claim.

Prepare inverse gains, detrending terms, scale factors, and other invariant coefficients once. Preserve the original arithmetic in a scalar reference first; changing operation order, reciprocal reuse, or FMA contraction requires numerical comparison. Do not enable global fast-math: nonfinite values and singular-response handling are part of the scientific contract. Also measure floating-point division throughput: the loop is not necessarily memory-bound just because it processes large arrays.

### Algebraic reduction and bounded experiments

The [legacy forward model](../../refs/kidscpp/include/kids/sweep/model.h) and current inverse support a more specific simplification. Define complex raw sample `y = I + iQ`, real normalization `s`, complex gain `g = normI + i normQ`, and baseline `b = intercept + slope * (f_probe - fp)`. The normalized resonator response is `z = (s*y - b)/g`.

The current inverse is algebraically:

```text
r + i*x = (1 + i*A) / (2*Qc*z)
        = k / (y - o)

o = b/s
k = (1 + i*A)*g / (2*Qc*s)
```

For fixed calibration, probe frequency, and scaling, this needs only **four prepared real numbers per tone**: the real and imaginary parts of `o` and `k`. For the corresponding noiseless forward model, the inverse recovers `x = (f - fr)/fr` and `r = 1/(2*Qr)`. This also explains why `Qr` and `fr` need not be fetched in the sample loop. Preserve them in the original calibration record. In particular, do not rename `r` to internal loss `1/Qi`, or subtract a reference offset, without an explicit scientific convention change.

This is our derivation from the local equations, not a library performance claim. It applies to the implemented `S21WithGainLinTrend` inverse, not to the other enum names. A diagnostics path that also returns transformed I/Q needs additional calibration information; four coefficients are sufficient for x/r only. A sweep changes probe frequency across samples, so these fixed-frequency coefficients cannot simply be reused for the whole sweep.

[The reproducible Python experiment](experiments/check_s21_inverse.py) compares a forward-model round trip, normalized complex inverse, legacy scalar arithmetic with explicit floating-point normalization, and the four-coefficient expression. On Python 3.14.0, seed 20261004, all 20,000 synthetic cases passed component checks with `atol=1e-15` and `rtol=1e-10`. The largest complex absolute error against known forward-model x/r was approximately `1.951e-16` for the prepared form; its largest relative complex error was approximately `1.125e-13`. These are experiment checks over the parameter ranges in the script, not science acceptance tolerances. The current one-tone test's numerical anchor also matched.

The same experiment deliberately demonstrates failure of the naive squared-denominator implementation at extreme magnitudes: `1/(1e160)` is representable but squaring the denominator loses it; a `1e-200` denominator squares to zero. A production implementation needs a validated numerical range or a scaled complex-division path, plus flags near the physical singularity. Precomputing ratios can itself overflow or alter cancellation. Correct algebra does not establish uniform floating-point equivalence.

[The C++ code-generation probe](experiments/s21_codegen.cpp) has an ordinary nested loop with raw buffer access, no templates, and no third-party dependencies. Apple Clang 21.0.0 on arm64 compiled it using C++23, `-O3`, and `-ffp-contract=off`; the compiler reported vectorization width 2 and the assembly contains vector double arithmetic/divisions. It uses neither fast-math nor an explicit SIMD library. This demonstrates vectorization of one arithmetic candidate on one target. It does not establish a speedup, production readiness, or any reason to remove CRTP/Eigen: the same loop can be the implementation of a statically specialized model operation.

Run the experiments from the repository root:

```sh
python3 design/experiments/check_s21_inverse.py
clang++ -std=c++23 -O3 -ffp-contract=off -Wall -Wextra -Wpedantic \
  -Rpass=loop-vectorize -Rpass-missed=loop-vectorize \
  -S design/experiments/s21_codegen.cpp -o /tmp/kidscpp-s21-codegen.s
```

Compare three kernel implementations on the same validated inputs: existing Eigen expressions, a fused scalar loop with compiler vectorization, and explicit SIMD only if the first two leave a demonstrated gap. Specialize diagnostic stores outside the inner loop. Use contiguous tones as the initial SIMD direction; benchmark tile sizes rather than retaining a hard-coded 4880-row block. Keep PSD's time-axis access separate, and measure whether tiled packing beats direct strided transforms.

The serial core must be reentrant. Each concurrent invocation owns any needed workspace and disjoint output. The GrPPI execution layer partitions batches or composes block-processing stages with an explicitly tested resource budget. Default to one level of parallelism: if Tolteca schedules observation blocks or Citlali parallelizes scans, internal solve parallelism should usually be disabled. Avoid global changes to OpenMP/Eigen thread settings. [oneTBB task arenas](https://uxlfoundation.github.io/oneTBB/main/tbb_userguide/Guiding_Task_Scheduler_Execution.html) are a candidate for bounded scheduling, not an automatic solution to mixing multiple runtimes. Eigen does not promise automatic threading for these elementwise expressions; its [threaded algorithms list](https://libeigen.gitlab.io/eigen/docs-nightly/TopicMultiThreading.html) is primarily other operations. Distinguish SIMD from threading in both API names and measurements.

NetCDF I/O must not be launched indiscriminately on numerical worker threads. The [Unidata FAQ](https://docs.unidata.ucar.edu/netcdf-c/current/faq.html) states that C-based NetCDF interfaces are not thread-safe. Use a documented serialized I/O layer or process-level separation for the chosen build. Move data into memory before parallel numerical work.

For PSD, cache the window and reusable work buffers, establish the FFT backend explicitly, and benchmark plan reuse. Define detrending, periodic versus symmetric window, overlap, one-sided scaling, Nyquist treatment, and short-input policy. Use [SciPy Welch](https://docs.scipy.org/doc/scipy/reference/generated/scipy.signal.welch.html) with explicit options as a comparison; do not rely on changing defaults. Streaming PSD needs retained overlap/history across chunks and must not average independently computed chunk PSDs as though they were a single full stream. If FFTW is selected, serialize planning and manage per-call buffers explicitly; its [thread-safety contract](https://www.fftw.org/fftw3_doc/Thread-safety.html) distinguishes planning from execution.

### Required benchmark evidence

Use fixtures covering one tone, the existing 649-tone file, and a representative full readout configuration. Cover empty/one-sample batches, SIMD tails, 2047/2048/2049 samples for PSD boundaries, 4880-row boundaries, and longer realistic chunks. Test diagnostics off/on, x/r together, one thread and bounded multiple threads, contiguous and supported strided input.

Record separately:

1. Calibration parsing and preparation latency.
2. Warm solve throughput in sample-tone pairs/second and nanoseconds/pair.
3. Allocation count, bytes allocated, and peak resident memory.
4. PSD runtime by segment/tone count and FFT backend.
5. Reader/writer throughput and Python conversion/copy cost.
6. End-to-end CLI and embedded observation runtime, including I/O, GrPPI scheduling, latency distribution, queue occupancy, ordering, and peak in-flight memory.
7. Clean/incremental compilation, compiler peak memory, installed header closure, and binary size.
8. Sweep acquisition-readiness latency: process/import and invocation costs, first/warm fit setup, residual/Jacobian callbacks, all-readout completion, tail latency, and accepted fit quality. Follow the [acquisition protocol](acquisition-fitting.md) before selecting the fitter architecture.

Record commit, dependency DAG, compiler and standard library, optimization/ISA flags, CPU, thread affinity/budget, data dimensions, masks, and calibration identity. Run repeated comparisons on a controlled host; distinguish a warmed microbenchmark from cold-file or full-observation timing. Inspect compiler vectorization remarks and generated code; the [Clang manual](https://clang.llvm.org/docs/UsersManual.html) documents optimization diagnostics. A removed abstraction is not itself proof of improvement.

Acceptance should require numerical agreement under a documented mixed absolute/relative tolerance and explicit invalid-mask equality, no unexplained performance regression beyond measured noise, no per-chunk allocation in the prepared `solve_into` path, and any scratch memory bounded by tile/thread configuration. Set numerical tolerances from the model's conditioning and scientific requirements; do not turn the synthetic experiment's thresholds into a universal tolerance or invent a speedup target now.

## Components and integration

Organize responsibilities into the following components. Target names are proposed; avoid splitting trivial helpers into separate libraries merely to mirror this table.

| Component | Responsibility and dependencies |
| --- | --- |
| `kids::models` | Shared parameter schemas, kind/model traits, CRTP evaluation, Eigen-based scientific data and views. No optimizer, command parser, or file discovery in model equations. |
| `kids::reduction` | Compiled supported timestream/sweep operations, preparation, numerical validation and diagnostics; model extension templates where needed. |
| `kids::execution` | GrPPI patterns and execution-policy configuration used by standalone and embedded workflows; sequential mode and bounded parallel configurations. |
| `kids::io` | Supported YAML/ECSV/NetCDF adapters, exact-file/manifest loading, schema conversion, provenance, and chunked output. May split by format if downstream package closure benefits. |
| `kids::spectral` | PSD with explicit cadence/window/history semantics and a tested FFT provider. |
| `kids::fitting` | Optional Ceres backend if retained; sweep/model operations remain usable without it. |
| `kidscpp` executable | CLI11 parser and a small application driver composing the above, installed in the standalone distribution. |
| Optional Python extension and `kids::kids` compatibility facade | Bindings for a demonstrated need and coordinated migration support; ordinary Tolteca uses its own NumPy implementation under the same tested contract. |

A private CMake dependency can still be needed at final link time for a static library. Installed package configuration must discover each selected component's actual closure. Test both a standalone installation with all supported I/O and an embedded reduction consumer without CLI/NetCDF/YAML/fitting requirements. An embedded caller may link the GrPPI component to compose work itself. Eigen and model templates remain legitimate public scientific dependencies. Avoid leaking CLI/parser headers through numerical headers and architecture-specific flags into portable wheels/buildcaches.

The Python binding accepts validated CPU float64 arrays with clear copying versus borrowing APIs. Keep Python owners alive while releasing the GIL; outputs must own storage or retain an owner. Free-threaded Python is a separately tested commitment, as explained by [nanobind](https://nanobind.readthedocs.io/en/latest/free_threaded.html). A Python binding is not a prerequisite for the standalone CLI.

Tolteca owns observation discovery and acquisition organization and can use its rich units/data model to prepare inputs. Citlali resolves its observation/calibration associations and can use Kidscpp's C++ ingestion. The standalone executable performs those preparation steps from explicit user inputs/manifests. All three share model semantics, parameter validation, and numerical operations. They can retain their own product-writing workflows or call Kidscpp's writer; there is no requirement to serialize through files at a library boundary.

## Implementation sequence and completion gates

| Stage | Deliverable | Completion gate |
| --- | --- | --- |
| 0 Baseline and acquisition measurements | Preserve merged Spack/build work; document current numerical behavior and build cost. Establish the actual acquisition caller/latency budget; start native versus Python/binding/CLI fitting comparisons on equivalent sweeps. Add focused reproducers and an independent scalar model oracle. | Distinguish scientific requirements from accidental legacy behavior. Account for startup, copies, required diagnostics, tail latency, and fit quality before narrowing the fitter API. |
| 1 Standalone vertical slice | Explicit calibration types plus header/ECSV ingestion, typed YAML job, CLI, chunked NetCDF input/output, and the same C++ solve entry point. Retain Eigen and GrPPI. | Installed CLI reduces a fixture using either source with matching outputs; no directory search or implicit fallback; errors explain missing/ambiguous calibration. Fractional normalization, empty input, result lifetime, and safe string writes are fixed along this path. |
| 2 Scientific type boundaries | Focused kind/model CRTP, explicit ownership, sweep coordinates/ingestion/evaluation, separated model equations and optimizer adapter; prototype the batched in-process fit boundary. | Both sweep and timestream operations have type/shape tests; unsupported combinations fail clearly; no restoration of finder-only structures. Keep fitting placement open. |
| 3 Execution contract | GrPPI fork/patch inventory, explicit execution capabilities, pipeline/farm/data-pattern tests, error and memory behavior. | Enabled backends execute the agreed compositions correctly; actual thread/queue limits are measured. Native/OpenMP baseline passes; optional oneTBB support is claimed only after compatibility tests. |
| 4 Numerical optimization | Compare Eigen, fused loops, and only then explicit SIMD; reusable preparation and workspaces. | Independent science checks, invalid masks, chunk equivalence, generated-code inspection, and throughput/memory/build measurements justify changes. |
| 5 Spectral and sweep completion | Validated streaming Welch, effective cadence, optimized bulk I/O; complete the fitter configuration selected by the early acquisition comparison. | PSD reference and round-trip tests pass; chosen fit path preserves objective, weights, bounds, quality, and shared calibration schema. |
| 6 Caller migration and release | Tolteca and Citlali adapters, dependency upgrades, component packaging and deprecation policy. | Representative real observations, CLI/library parity, x86-64/arm64 GCC/Clang coverage appropriate to deployment, installed consumers, provenance, and documented migration. |

Stage 1 is an end-to-end feature, delivered as small reviewable commits: typed preparation and correctness fixes; exact ECSV/header adapters; YAML/CLI; then chunked read/solve/write verification. It must not conclude at an isolated four-coefficient kernel or a help-only executable. Start with the supported S21 inverse and existing scientific libraries; improve the generic sweep/model interfaces while the acquisition comparison establishes the fitting boundary. The comparison starts in stage 0; it must not wait until spectral completion or force a premature optimizer decision.

The GrPPI [replacement gate](grppi-assessment.md#replacement-gate) is independent of kernel tuning. No replacement is recommended by this audit. Backend maintenance and performance fixes can proceed while preserving application patterns and compatibility with Citlali.

Introduce additive APIs alongside the existing facade while consumers migrate. Removing old public types requires a declared breaking-version decision if 3.1 is treated as stable; otherwise document the coordinated v3 development transition. Release implementation changes with a new immutable source identity; never repin the existing 3.1.0 release to a different commit.

## Status and next work

Completed here: local `v3.x_spack` fast-forward into `v3.x`, source/dependency audit, original and subsequent GrPPI paper review, revised standalone/library architecture, Python sweep-workflow/invocation audit and acquisition benchmark protocol, two limited algebra/code-generation experiments, a runnable [real-data timestream comparison](benchmarks/timestream/results/2026-10-04-macos-arm64.md), and a [sweep preparation comparison with 13-job bursts](benchmarks/sweep_prepare/results/2026-10-04-macos-arm64.md). These experiments support a native acquisition path alongside an embedded array API for Python workflows. The architecture and CLI examples remain proposals. No production CLI, ECSV adapter, C++ fitter, production kernel replacement, or replacement runtime has been implemented in this research change, and no remote branch was pushed.

The next work includes completing the acquisition comparison through fitting, required checks, accepted calibration, and output handoff, plus the standalone vertical slice above. Preparation and timestream latency have been measured; full acquisition-readiness latency has not. Decisions to keep Eigen, GrPPI, critical CRTP, and C++ scientific I/O are explicit. The final fitter choice, winning kernel/FFT implementations, and optional backend upgrades remain evidence-dependent decisions.
