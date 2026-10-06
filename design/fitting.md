# Native sweep fitting — `kids.fit/1`

This refactor preserves v1 fitting. It changes organization, typed output and
controller integration; it does not introduce a different scientific optimizer.
The [acquisition specification](cross-language-conformance.md) governs indexing,
completion, received samples, probe/chan tables and row retention. This is the
reference for an independently maintained Python implementation.

Build matching Tula and Kidscpp working checkouts. The new Tula Ceres helper is
not in the immutable Tula 3.1 release source pin. Spack development environments
must use the local checkouts with `+fitting`; release pins are not advanced here.

## FIT-01 — Architecture and models

| Layer | API / target | Responsibility |
| --- | --- | --- |
| Equations | `model/gainlintrend.h`, `kids::reduce` | Scalar-templated CRTP equations, independent of Ceres and runners |
| Channel | `fit_channel`, `kids::fitting` | D21 initialization, two S21 fits, flags, diagnostics |
| Sweep | `reduce::SweepFitter`, `kids::workflow` target | Eigen columns, channel identity, GrPPI execution |
| File | `workflow::run(FitConfig)`, `kidscpp fit` | Input selection, reduction, NetCDF/ECSV, logging, publication |

The public fitting interface uses spans and ordinary value types; it does not
expose Ceres. The numerical implementation uses Tula's `ceres_utils` helper,
`AutoDiffCostFunction`, `SubsetManifold`, `DENSE_QR` and one Ceres thread per
channel. Workflow parallelism uses the existing GrPPI execution policies.
Default execution is sequential, suitable for thirteen independent ROACH jobs.
There is no global pool. `kids::reduce` remains Eigen-only. The installed
Tula package still discovers its enabled dependency closure even when a consumer
requests only fitting; the fitting target itself does not link file I/O/runners.

The only supported fit/evaluation family is `gainlintrend`, model identity
`S21WithGainLinTrend`, version 1. The unstable `gain`, `trans`, `translintrend`
and basic alternatives have been removed; CLI/YAML/library requests for them
fail explicitly. D21 remains an internal initialization step, not an alternative
exported model. With `t = 2 Qr (f-fr)/fr`,
`h = (Qr/Qc) (1+j A)/(1+j t)` and
`S21 = (normI+j normQ)*h + (slopeI+j slopeQ)*(f-fp) + interceptI+j interceptQ`.

The concrete model owns its parameter declaration and compile-time Ceres block
size. Storage and workflows do **not** prescribe eleven columns. `ModelSchema`
carries a name, positive version, and ordered `{name, unit}` parameter records;
`ModelParamsTable.parameters` is a dynamic channel-by-parameter matrix and
`ChannelFit.parameters` is a vector. A library-created calibration must supply
its schema explicitly. The workflow obtains its schema from channel fit results.
All channels in one table share that descriptor.

Gainlintrend version 1 declares
`fp Qr Qc fr A normI normQ slopeI slopeQ interceptI interceptQ`;
`fp/fr` have Hz units and other parameters use native IQ/coefficient units
(empty unit). Names are unique ASCII identifiers, distinct from handoff and
diagnostic columns. Parameter count and storage order come from the descriptor.
The solver checks supported identity/version, names and units once, and resolves
column order before building its vectorized coefficients. Reordering storage
must not change numerical results.

### FIT-01a — Model schema on disk

Primary `kids.fit/1` ECSV includes authoritative metadata:

```yaml
model: S21WithGainLinTrend  # compatibility alias; must agree with name
model_schema:
  name: S21WithGainLinTrend
  version: 1
  parameters:
    - {name: fp, unit: Hz}
    - {name: Qr, unit: ''}
    # remaining model parameters, in their declared order
```

The full parameter list is emitted, not the abbreviated example above. Every
listed parameter must have a scalar numeric column with matching units. ECSV
column order itself is independent of descriptor order. `f_in`, `f_out`, `flag`
and diagnostics are separate from model parameters. Readers preserve unknown
model identities, versions, parameter counts and units; numerical fitting/solving
rejects unsupported models. No conversion into a nominal gainlintrend layout is
performed. Gainlintrend frequency units may be normalized to Hz on ingestion;
unknown-model units are preserved verbatim. Adding an evaluator must not require
changing generic table/NetCDF transport.

Unversioned old ECSV and raw headers without a descriptor use the documented v1
gainlintrend compatibility profile. A versioned ECSV without `model_schema` is
an error. `--legacy_output` is limited to gainlintrend in its legacy column order;
it cannot silently strip another model's identity.

Tlaloc projects `f_out f_in flag` followed by the descriptor's parameters.
`modelParamsNum` is already allocated from the incoming count; model names were
global across blocks. The updated writer sizes name storage to the actual
longest name and writes YAML `model_schema_<slot>` attributes on
`Header.Toltec.ModelParams`. Missing/empty attributes denote legacy slots. The
repeater retains its existing NUL-terminated names string and carries the
serialized descriptor as a second NUL-terminated string in the same bounded
payload. Oversize descriptors fail, never truncate. Upgrade both endpoints to
preserve descriptors; an old receiver ignores the trailer.

A raw classic NetCDF file still has one unlimited acquisition dimension. Its
parameter dimension, global names and tone dimension remain fixed. A changed
column count/order/name or tone count during an open file is rejected before
updating tones/parameters; start a new file for such a change. Identity/version
and units are recorded per slot, so a later descriptor is not retroactively
assigned to an earlier legacy calibration. Arbitrarily different block layouts
inside one file would require a future acquisition-format revision.

## FIT-02 — Inputs and channel identity

Fit one selected sweep block in its identified probe order. Default selection is the last
completed block under the post-sweep subprocess contract. `--rolling` and
completion evidence retain the existing acquisition semantics. Header model
slots are historical calibrations, not initial results of the current sweep.

Each channel uses actual received frequency/I/Q pairs. Missing dwells are not
interpolated or reshaped onto a nominal grid. Duplicate frequencies must be
reduced first. Nonfinite pairs are counted and excluded together; a channel
with too few valid pairs remains in the result with flags. All-zero I/Q is an
unusable fit. No quality flag or tone mask removes or sorts a channel.

The file workflow defaults to all input tones in order. Explicit channel
selection remains useful for diagnostics, but a subset is not a complete
Tlaloc acquisition handoff. Tlaloc validates count and contiguous input order.

## FIT-03 — V1 numerical contract

Default settings: Lorentz window Qr 20,000; quality limits Qr 500–50,000;
minimum gain 1; large-offset threshold six window widths; Cauchy scale 2;
50 Ceres iterations with Ceres default stopping tolerances. Qr/frequency limits
are **post-fit flags**, not optimization bounds. Parameters and residuals remain
in physical Hz and input IQ units. `iq_scale` is diagnostic only.

1. Work in a private frequency-sorted buffer, keeping I/Q and uncertainty paired.
   For distinct frequencies, median-smooth I and Q separately with five received points. Repeat the first
   and last valid smoothed value over the two endpoints on each side. Apply
   Tula's NumPy-style gradient on actual frequencies: central differences for
   uniform spacing, three-point unequal-spacing coefficients otherwise, and
   first-order endpoint differences. This is v1's default, not Savitzky–Golay.
2. Fit D21, `g/(1+jt)^2 + slope`, with parameters
   `fp Qr fr normI_d21 normQ_d21 slopeI slopeQ`. Initialize
   `(f_in, window_qr, f_in, 1, 0, 0, 0)`; fix only `fp`.
   Its window is centered at `f_in`. Record convergence, frequency, offset and
   Qr flags separately.
3. Initialize S21 basic parameters `(f_in, window_qr, 50000, f_in, 0)`.
   If D21's frequency is in the measured range, copy its Qr/fr.
   initialize `normI=-normQ_d21*fr/2/Qr/Qr` and
   `normQ=normI_d21*fr/2/Qr/Qr`; gainlintrend copies the D21 slopes.
   Otherwise use gain `(1,0)` and zero slopes. Recenter the S21 window at D21 fr only when neither D21
   frequency-out-of-range nor large-offset is set.
4. First S21 pass fixes `fp=f_in`, `Qr=seed Qr`, `Qc=1`, `A=0`.
   Second pass frees Qr, retaining the other fixed values. V1 reapplied model
   defaults each call: gain `(normI,normQ)` resets to `(1,0)` for pass two;
   other fitted values carry forward.
5. Evaluate flags on the second-pass parameters. Return fitted fr as `f_out`
   unless its out-of-range or large-offset flag is set; those return `f_in`.
   Nonconvergence, low gain or Qr flags alone do not replace `f_out`.

For window width `w=center/window_qr`, `x=2*(f-center)/w`, each residual is
`(data-model)/error`. Errors are 1 (none), `exp(x*x/2)` (Gaussian), or
`sqrt(1+x*x)` (Lorentz). Boxcar sets errors to infinity outside
`[center-w/2, center+w/2)`; recentering retains the intersection of the old and
new supports, matching v1. The Cauchy loss is applied **once to the entire
channel's 2N residual vector**, giving cost `2*log(1+sum(residual²)/4)`.
It is not independent outlier rejection per sample.

V1 has a retained compatibility quirk: if pass two costs more than 1.1 times
pass one, bit 1 (`D21FitsBetter`) and convergence come from pass one, but the
returned parameters still come from pass two. This round preserves that
behavior. New `initial_cost`, `final_cost`, `iterations` and `termination`
describe the actual second pass; `first_pass_cost` makes the distinction visible.
Consequently `converged` and `termination` can disagree in that flagged case.

No log-Qr coordinates, IQ rescaling, hard Qr/fr bounds, multiple starts or
pointwise robust losses are introduced. Non-default loss/uncertainty switches
are explicit experiments, not v1 parity claims. `--use_uncertainty` divides S21
residuals by `std/sqrt(received count)` in addition to the window; it does not
pretend differentiated samples have independent errors. The optional v1
Savitzky–Golay and configurable smoothing paths are not exposed this round.

### Ordered probe axes

BlockIdentify fixes the probe axis. SweepReduce always returns per-probe means
and population standard deviations; it never combines revisited frequencies.
The fitter accepts any probe ordering. After the existing invalid-pair filtering,
it stable-sorts an owned buffer of paired frequency/I/Q/uncertainty values. It
never mutates the block index, raw arrays, reduced arrays or tone-row order.
Distinct-frequency sweeps retain the existing v1 D21/S21 calculations.

Repeated frequencies remain separate measurements in both S21 passes, with
individual uncertainties when weighting is enabled. For D21 initialization only,
a temporary distinct-frequency buffer uses the arithmetic mean of reduced I/Q
across equal-frequency dwells (equal dwell weight, not raw-sample or inverse-
variance weight). This prevents zero frequency differences in the derivative.
The five-point median/gradient requires at least five distinct usable frequencies;
fewer yield `fit_insufficient_data | fit_unusable`, NaN parameters and `f_out=f_in`,
while retaining the tone row. Diagnostics count all accepted S21 measurements,
including repeats. Fitter weighting remains the separate `use_uncertainty` option.

## FIT-04 — Flags and diagnostics

| Bit value | Meaning |
| --- | --- |
| 1 | Second-pass cost >1.1 × first-pass cost (v1 `D21FitsBetter` quirk) |
| 2 | D21 large offset |
| 4 | D21 not converged |
| 8 | D21 fr outside measured range |
| 16 | D21 Qr outside quality limits |
| 32 | S21 large offset |
| 64 | S21 not converged |
| 128 | S21 fr outside measured range |
| 256 | S21 Qr outside quality limits |
| 512 | V1 low-gain check: hypot(parameters 5,6) below minimum |
| 2048 | Too few valid samples |
| 4096 | Nonfinite/invalid paired samples were excluded |
| 8192 | Unusable fit; retain input tone and NaN model parameters |

Bit 1024 remains reserved for v1 JointFit; this implementation does not perform
joint fitting.

Diagnostics include counts, rejected pairs, seed fr/Qr, actual window center,
selected/total iterations, second-pass termination, usability/convergence,
initial/final/first-pass costs, unweighted per-component IQ RMS, elapsed time
and maximum received IQ magnitude. Fit failure is local to a channel; malformed
shapes, duplicate frequencies or unknown configuration keys fail the job.

## FIT-05 — ECSV and Tlaloc

The standard product is **`{file_stem}.ecsv`**. `kidscpp fit input.nc` writes
`input.ecsv` in the invocation directory. `-o PATH` sets an exact destination;
the low-level library derives the same default if `FitConfig.sweep.output` is empty.
No directory glob or hidden calibration discovery occurs.

The primary report is typed `kids.fit/1` ECSV, with schema-described model/frequency
float64 columns, int64 `chan`/`flag`/count/status columns and floating diagnostics.
Frequencies carry Hz units. Metadata includes observation/subobservation/scan,
ROACH/accumulation length when present, source, selected block, acquisition
status, model descriptor, algorithm `v1` and explicit fit options. Float output has
round-trip precision. `--legacy_output PATH` optionally writes the old 14-column
all-float ECSV; it is not the default or required by updated Tlaloc.

Optional processed NetCDF and block/probe/chan tables publish before the primary
report. Products are written to temporary files and published without replacing
existing files. The caller owns replacement policy for repeated acquisition
passes, which produce the same filename for the same raw file.

Tlaloc's `codex/kids-model-ecsv` branch starts at `tula_ecsv_with_spack` commit
`e930bcc`. Its reader uses Tula ECSV typed columns and projects the fourteen
named `f_out f_in flag` + descriptor-listed model columns into the current NetCDF header
layout. Diagnostics and nested/string metadata do not become model parameters.
It accepts legacy reports for migration, checks schema/model/dtypes, channel
order, handoff frequencies and observation fields, and retains flagged rows.
For an acquired target sweep the manager requires the original tone count and
matching ROACH before changing its model. Failed reducers do not trigger a
reload of the previous report.

The installed `reduce-kids.sh` adapter implements target reduction in the
existing subprocess protocol. It resolves the acquisition symlink, writes the
actual observation's `{file_stem}.ecsv`, stages each call and atomically replaces
the product after success; the existing `targ_freqs.dat` handoff is a symlink to
that ECSV. The first/second sweep calls therefore remain supported. Plotting,
VNA/finding and other actions are delegated to the deployment's existing reducer.
See Tlaloc's `docs/kids-model-ecsv.md` for configuration and tests.

```sh
kidscpp fit observation_tune.nc
kidscpp fit observation_tune.nc -o results/observation_tune.ecsv \
  --processed_output results/sweep.nc --probe_output results/probes.ecsv
kidscpp solve timestream.nc -o solved.nc --model_params results/observation_tune.ecsv
```

```yaml
schema: kids.reduce/1
operation: fit
input: observation_tune.nc
output: results/observation_tune.ecsv
processed_output: results/sweep.nc
fit: {model: gainlintrend, window: lorentz, window_qr: 20000, loss: cauchy, loss_scale: 2}
execution: {mode: seq, threads: 1}
tables: {block: results/blocks.ecsv, chan: results/chans.ecsv, probe: results/probes.ecsv}
```

YAML paths are relative to the job file, except the omitted output's documented
invocation-directory default. CLI and YAML use the same workflow and reject
unknown keys. `--threads` budgets one process; it does not budget all ROACH jobs.

## FIT-06 — Validation and numerical evidence

`tests/compare_fitting.py` executes both programs on real data and records inputs,
versions/hashes, channel identities, flags, parameter differences, model residuals
and process timings. The v1 executable is `789f10c-dirty`; the nearby source HEAD
is `4a3428e`, so executable provenance is recorded separately. The archived
[parity report](benchmarks/fitting/2026-10-05-v1-parity.json) covers thirteen files,
6,256 tones (eleven ROACH tune files from observation 110248, target 110246 and
633-channel tune 131289).

- Every output row and input frequency is retained in order; all 6,256 flags match.
- Maximum handoff-frequency difference is 0.177204 Hz. The largest fitted-fr
  difference is 17.9901 Hz on a flagged, out-of-range fit whose handoff falls
  back to the original tone. These are numerical comparisons, not bitwise identity.
- Common-window and unweighted RMS ratios have medians indistinguishable from 1.
- The thirteen-channel checked-in `tests/conformance/fitting-v1.txt` fixture includes
  converged, nonconverged, large-offset and Qr/frequency-flagged results. Inputs
  are the old executable's reduced frequency/I/Q for tune 131289; expected values
  are its fit report. No current implementation generates those expected values.

The historical [family audit](benchmarks/fitting/2026-10-05-family-parity.json)
records the earlier experiment with the now-removed families. It is retained as
provenance, not a declaration of supported models. Translation results were
sensitive to solver/build changes; those families must be assessed independently
before any future reintroduction.

`tests/legacy_model_consumer` now compares **gainlintrend only** on thirteen real
fixture channels. It compiles the original v1 header against current Ceres/Tula,
independently executes D21 and both S21 passes, and compares seeds, flags,
handoff frequencies and model responses. This separates code reorganization
from the archived executable's older Ceres/toolchain.

The optional original-source test avoids bundling legacy code:

```sh
cmake -S tests/legacy_model_consumer -B build-native/legacy_model_consumer \
  -DLEGACY_KIDS_SOURCE=/path/to/read-only/v1/kidscpp \
  -DCMAKE_PREFIX_PATH=/path/to/matching/development/installs
cmake --build build-native/legacy_model_consumer
ctest --test-dir build-native/legacy_model_consumer --output-on-failure
```

Fresh-process, warm-filesystem timings on this macOS arm64 host, five interleaved
single-process repetitions and three bursts of thirteen processes reading the
same 633-tone file (not thirteen distinct simultaneous ROACH files):

| Workload | V1 | V3 |
| --- | ---: | ---: |
| Sequential preparation + fit + primary output, median | 0.988 s | 0.716 s |
| V3 four channel workers, median | — | 0.253 s |
| Thirteen independent sequential processes, median burst wall time | 1.615 s | 1.149 s |

These are local measurements, not a deployment performance guarantee. Earlier
files `2026-10-05.json`, `local-minima.png` and `plot_review.py` in this directory
record the **superseded numerical experiment** (different bounds/loss/seeding).
They are not evidence for the current v1-preserving implementation.

Ceres modernization references:
[automatic differentiation, loss groups and manifolds](https://ceres-solver.readthedocs.io/latest/nnls_modeling.html),
[dense QR and solver summaries](https://ceres-solver.readthedocs.io/latest/nnls_solving.html).
Modern APIs do not require changing the scientific objective. The helper uses
constructors supported by the installed Ceres 2.2 release rather than relying
on unreleased documentation examples.

The [schema-refactor comparison](benchmarks/fitting/2026-10-05-schema-parity.json)
checks all thirteen files against the immediately preceding native implementation:
all 6,256 tones have exactly identical channel IDs, input/output frequencies,
flags and every fitted parameter. This is distinct from the v1 executable
comparison and its cross-toolchain tolerances.

Schema validation adds unknown-model/count/unit round trips (three and seventeen
parameters), column-order
invariance, unsupported-version rejection, strict descriptor/column validation,
repeater framing, long NetCDF names and a two-slot classic-file update with only
one unlimited dimension. Archived v1 comparisons continue to test numerical
behavior separately. Validation after the schema refactor: 57/57 release tests, 57/57 Apple-clang
ASan/UBSan tests, four Tlaloc non-hardware tests, installed fitting/legacy-source
consumers and the actual Tlaloc reader consuming a new 633-tone report. Manager,
UDP and NetCDF writer translation units pass native syntax checks. Hardware
acquisition/deployment has not been run.
