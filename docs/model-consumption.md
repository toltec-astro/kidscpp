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

## Recovery

Keep the acquisition probe frequency, accumulation length and serialized gain
reference with the model. Preserve fit, calibration and per-sample flags in
downstream processing. A rejected inverse must not silently substitute a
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
