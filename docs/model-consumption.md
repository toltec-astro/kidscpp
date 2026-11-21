# Consume fitted acquisition models

Use the exact Kidscpp and Tula source revisions from the comparison manifest.
The package version alone is insufficient: the physical solver and typed
calibration schema are additional source changes beyond the earlier Spack build.

## Model selection

Select either an ECSV model report or the acquisition header with an explicit
list of stubs. Stub modes are `override` and `default`; list order is significant.
A stub's existence does not select it. Keep its raw acquisition as the base.

The reader preserves the model descriptor, parameter names and units, channel
identity and fit flags. Versioned reports require their `model_schema`.
The legacy unversioned GainLinTrend table remains a historical input format.
It must not be used to interpret physical affine/delay coefficients.

The Python physical fitting backend and the native GainLinTrend fitting backend
are distinct implementations. Kidscpp consumes exported affine/delay models;
selecting the native fitter does not request the Python physical fit.

## Solving

Keep the acquisition probe frequency, accumulation length and serialized gain
reference with the model. Preserve fit, calibration and per-sample flags in
downstream processing. A rejected solution must not silently substitute a
different model. Joint groups retain their explicit channel and resonance IDs;
they are not independent per-channel fits.

For comparison, use identical input samples, model selection and flags in the
standalone solver and Citlali. Check finite values and NaNs as well as numerical
differences. The physical-solver and reduction-I/O tests cover invalid schemas,
unsupported calibration and identity mismatches.

## Build and test

Build Tula's fitting, ECSV, NetCDF, Eigen, logging, enum and GrPPI components
first. The standalone `kidscpp` executable additionally requires CLI11 2.4 or
later. `KIDS_BUILD_CLI=OFF` permits a library-only test build; it does not qualify
the standalone commands or Python subprocess integration.

```sh
cmake -S . -B build -DKIDS_BUILD_TESTS=ON -DKIDS_BUILD_CLI=OFF
cmake --build build
ctest --test-dir build --output-on-failure
```

Supply the installed dependency prefixes through the deployment environment or
`CMAKE_PREFIX_PATH`. Use a new installation prefix for the comparison build.

## Complete ECSV headers in stubs

`Header.Toltec.ModelParams` and `Header.Toltec.ModelParamsHeader` form an atomic
model group. `ModelParams:ecsv_header_<block>` contains the complete empty ECSV
table template for that slot. The same report parser handles standalone ECSV
and reconstructed stub tables. Source normalization is the ECSV metadata
`Header.Toltec.AccumLen`; it never overrides the acquisition's accumulation length.

Python and native producers share `kids.fit/1` flags. `fit_joint_required` routes
to full group solving, while `fit_unusable` vetoes a model. Joint metadata retains
full affine/delay gain coefficients, all resonators, `a_nl` and the stationary
branch. Solving holds `b=2*a_nl*r_reference^3` fixed as loss and resonance vary.
The Jacobian includes the nonlinear detuning derivative with respect to loss.
Independent starts test competing solutions; unresolved alternatives return
`ambiguous_solution` and NaNs. Joint sample flags use uint16, including iteration
and stalled-solver diagnostics. A full-rank reference Jacobian alone does not
establish a unique solution.

The `kids_model_report` test executable accepts a YAML/JSON request containing
`ecsv`, `stub`, `block`, `I`, `Q`, `normalization` and scaled `states`; its second
argument is the output YAML path. It exercises both readers, forward response,
Jacobian, independent-channel masking and production joint dispatch. Tolteca's
`test_joint_model_native.py` generates fresh nonlinear fits for both 145609 blocks
and drives this comparison. Rejected samples are compared as flags and NaNs.

## Sweep anchor and continuity

Coupled groups default to sweep-anchored selection. The first accepted state
must be within `state_step_max` (default 0.25) of the fitted sweep, in alternating
`dr/r_reference` and `dfr/(2*r_reference*f_reference)` coordinates. Subsequent
samples use the last accepted state. The limit expresses an operational
small-evolution assumption. It is not an uncertainty estimated by the fit.
Independent starts are checked at every sample. Two admissible solutions remain
ambiguous; no admissible numerical solution produces `outside_domain` and NaNs.

`JointTimeStreamSolver::solve` optionally accepts a `JointSolveCheckpoint*`
and a sample reset mask. `solve_joint_timestream` supports checkpoints keyed by
group. Keep each checkpoint with the same acquisition, channel selection and
calibration. The solver does not retain hidden stream state. Nonfinite samples
and resets re-anchor to the sweep; finite rejections retain the last accepted
state. Ordered chunk boundaries alone do not reset a supplied checkpoint.

The acquisition adapter uses `joint_state_step_max` and resets on packet-counter
gaps. Its new calls start separate sequences unless the array API carries a
checkpoint. Saved joint metadata records `branch_selection: sweep_continuity`
and `state_step_max`. For independent-solution diagnostics, construct the
numerical solver with `continuation=false`. This still rejects unresolved
competing solutions. Numerical acceptance does not establish fit quality.
