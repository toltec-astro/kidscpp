# Kidscpp 3.1

Kidscpp is the TolTEC KIDs sweep-preparation, fitting and timestream-solving library
and standalone tool. The
`v3.x` branch is an ordinary CMake package with an owned decentralized
Spack recipe.

The Spack work has been merged from `v3.x_spack`. See the
[modernization proposal](design/modernization.md) for the standalone CLI and
library design, YAML/ECSV/NetCDF ingestion, typed sweep and timestream APIs,
dependency audit, and performance validation plan. The
[GrPPI assessment](design/grppi-assessment.md) covers parallel-pattern retention
and replacement criteria.
The [real-data timestream benchmark](design/benchmarks/timestream/README.md)
compares xarray, NumPy, Python calling Eigen, and standalone Eigen, separating
process startup, recurring ingestion, and resident kernel time.
The [sweep preparation benchmark](design/benchmarks/sweep_prepare/README.md)
measures the actual Python `SweepReducer`, an equivalent native preparation
prototype, and bursts of 13 independent file jobs.
The [cross-language behavior specification](design/cross-language-conformance.md)
is the normative Python matching reference for indexing, axis identity, rolling
completion, the 90% heuristic, packet loss and paired frequency/I/Q reduction.
It includes shared [acquisition fixtures](tests/conformance/acquisition-v1.yaml)
and [sweep/solve fixtures](tests/conformance/v1.yaml), checked by the native
conformance tests. Independent NumPy/Eigen implementations need no native Tolteca
extension. An [optional Python interface](python/README.md) exposes the production
C++ operations for direct tests and future optional acceleration. It includes an
installed-consumer parity gate against the independently installed Tolteca,
with explicit coverage and remaining conformance gaps. The
[acquisition validation](design/acquisition-validation.md) adds staged-file
parity, the local Tlaloc model round trip, and a measured 13-process workload.

The [native implementation and Python handoff](design/native-implementation.md)
describes the implemented API, CLI/YAML schema, ECSV/NetCDF profiles, migration
requirements and conformance fixtures. Python matching is separate work. The native axis tables follow the Python mapper
schema, use Eigen::Index and contiguous Eigen columns, and are embedded in NetCDF
with optional Tula-compatible ECSV exports. `--log_level` controls Tula diagnostics
on stderr.

## Processing API

Use `kids::reduce` for processing operations. Headers are organized under
`kids/data/` (arrays, block/axis tables and views), `kids/model/` (schemas and
scalar-templated equations), `kids/reduce/` (steps and file configuration), and `kids/io/`
(native reader and product writers). Build targets isolate dependency costs;
`kids::workflow` links the optional file/GrPPI drivers in `kids::reduce`.
See the [architecture review](design/architecture-review.md) and
[slides](design/kidscpp-native-reduction.html).

`ToltecAcquisition(path)` opens the file. `BlockIdentify(config)(acquisition)`
returns `BlockIndex`, including completion and coverage state. Reading a block
returns owned `BlockData`; resident arrays can use `BlockView`. Both feed the
same sweep/timestream operations. See the [API reference](design/block-data-api.md).

## Ownership boundary

Kidscpp owns:

- raw TolTEC NetCDF metadata inspection;
- file-slice to `KidsData<RawTimeStream>` conversion;
- `BlockIdentify`, block/axis tables and `SweepReduce` with Eigen mean/stddev;
- `ModelParamsTable`, `TimeStreamSolver` and `TimestreamReduce`;
- native Ceres gainlintrend fitting with static model equations and row-preserving tune reports;
- standalone `kidscpp solve`, `sweep`, `fit`, `status` and `run` commands; and
- installed `kids::reduce`, `kids::fitting`, `kids::io`, `kids::workflow` and `kids::kids` targets.

Citlali selects observation files and sample slices, then calls the Kidscpp
reader and solver APIs. The numerical core consumes explicit arrays and axes. File workflows run
`BlockIdentify → SweepReduce/TimestreamReduce → DataProdOutput`; sweep fitting adds
`SweepFitter` before output. Small CRTP signal views and model equations retain
static dispatch. The Citlali compatibility API remains available. The native fitter and its
scientific/output contract are described in [design/fitting.md](design/fitting.md);
Python can retain its independent implementation.

**Caller migration is required:** directory-based model parameters discovery and
silent fallback have been removed. Supply an exact ECSV file or header model,
explicit channel alignment, and normalization metadata or a divisor. Citlali
and Tolteca caller changes are outside this Kidscpp-only implementation.

## Use

```cmake
find_package(kidscpp 3.1 CONFIG REQUIRED)
target_link_libraries(my_target PRIVATE kids::kids)
```

Its exported config discovers Tula and propagates the complete installed target
closure.

To use only the numerical core, without discovering Tula or NetCDF:

```cmake
find_package(kidscpp CONFIG REQUIRED COMPONENTS reduce)
target_link_libraries(my_target PRIVATE kids::reduce)
```

```console
kidscpp solve timestream.nc -o solved.nc --model_params_accumlen 524288
kidscpp sweep tune.nc -o reduced.nc --block_output blocks.ecsv \
  --chan_output chans.ecsv --probe_output probes.ecsv
kidscpp status tune.nc
kidscpp sweep tune.nc -o rolling.nc --rolling
kidscpp run reduce.yaml
```

The first example explicitly declares the model parameters accumulation length;
choose the value appropriate to the supplied model. The CLI requires CLI11
>=2.4 at build time (`KIDS_BUILD_CLI=OFF` disables it). Dependencies remain
package managed, with no vendoring or configure-time downloads.

Multiword long options use underscores, matching the Tolteca/Tollan CLI:
`--probe_output`, `--model_params`, `--log_level`, and so on. Earlier hyphenated
spellings remain compatibility aliases. YAML field names are unchanged.

Acquisition defaults preserve every input tone in its original order, including
failed fits. Source fit flags and model parameters-status flags are retained; an
unusable inverse produces flagged NaN in that channel, without dropping it or
aborting the other channels. By default, `sweep` uses the acquisition subprocess
contract: the caller confirms that the last acquired block has finished.
With `--rolling`, the unconfirmed tail remains ongoing and the latest completed
sweep is selected. `--completed_through N` supplies an exclusive block boundary
confirmed by the caller. Nominal sample counts are a separate coverage diagnostic.
The useful 90% received/expected-sample heuristic is reported as `likely_complete`
for each sweep. `--accept_sweep_heuristic` allows it to select a rolling tail,
explicitly labelled as inferred completion; `--sweep_completion_fraction` changes
the default 0.9 threshold. Packet checks detect gaps within LO dwells, with uint32
rollover handling, and distinguish duplicates/backward counters. Deliberate pauses
between dwells do not count as packet loss. Reduced products retain these checks
in their `acquisition_status` YAML attribute. Reduction uses actual received
LO/I/Q pairs and counts, including short or missing dwells, without manufacturing
missing frequency points or shifting later I/Q onto nominal sample positions.
Use `--all_blocks` or explicit `--blocks` for diagnostic selection, including
ongoing sweeps. `status` emits YAML with the completed/ongoing blocks and probes;
it assumes a rolling snapshot unless given `--last_block_complete` or a completion
boundary. Preallocated tone/model slots do not count as acquired blocks.
See the implementation notes for the current writer's live-read limitations.
`kidscpp fit observation_tune.nc` writes `observation_tune.ecsv` in the current
directory. The typed report carries a model name/version, ordered parameter names/units, original channel IDs,
fit flags and diagnostics. Fitting preserves v1's numerical procedure; optional
`--legacy_output` exports the retired 14-column format. See
[the fitting reference](design/fitting.md) for CLI/YAML usage and Tlaloc integration.

`spack_repo/develop.yaml` declares the local `kidscpp` development spec and
source path. Deployment environments compose this repository-owned metadata
with the equivalent declarations from TulaCMake, Tula, and Citlali.

The Spack `+openmp` variant (enabled by default) selects the matching Tula
performance closure. `kidscpp~openmp` preserves the same Kidscpp APIs while
building its transitive Tula/GrPPI layer without an OpenMP runtime.
`+cli` builds the standalone command and declares CLI11 as a build dependency.

## Development and tests

From an activated `tolteca_deploy` development location:

```console
cd ../toltec_astro_dev
source dotbashrc
just cpp-install
spack -e "$TOLTECA_CPP_ENV" install --test=root --overwrite kidscpp
```

Select `development/linux-gcc14` or `development/linux-llvm20` in
`location.yaml`; both use C++23. The complete development suite has 40 tests covering
indexing, reduction, model parameters, flags, metadata and slice ingestion, ECSV,
YAML/CLI, growing-file lifecycle status, distributed packet loss, GrPPI execution,
product serialization, legacy solver migration,
PSD construction and independent conformance fixtures. When the exact sibling
`tolteca_test_data` fixture exists, configuration enables the real reader
case. Source-release builds retain generated NetCDF coverage without reporting
the unavailable large-data case as a skipped success.

`tests/installed_consumer` independently verifies the installed `kids::kids`
package. TulaCMake's focused matrix recipes remain available for package-level
regression work; deployment and full-chain installation use the location.

The installed `<kids/version.h>` reports artifact identity: semantic/source
version, tree state, compiler, C++ standard, package spec, and DAG hash.
Deployment profile and lock identity are runtime properties and are not
embedded in a shareable Kidscpp installation. The current clean-source recipe
selects immutable commit
`06b3130ba7f6f96b509011c5855f635f76a25087`; final tag naming is intentionally
deferred.

For coordinated Tune-model comparison, see [model consumption](docs/model-consumption.md).
