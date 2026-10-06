# Resident Python/native sweep comparison

Measured with the optional installed Kidscpp interface and the independent
Tolteca `SweepReducer.reduce_samples`, using the final block of reference tune
131289: **1,770 received samples × 633 channels, 177 dwell bins**. Both calculate
I/Q means and population standard deviations. Outputs were compared before
timing at rtol 1e-12 / atol 1e-9.

| Resident input and operation | Median time |
| --- | ---: |
| float64 NumPy → native Eigen reduction | 2.73 ms |
| int32 NumPy → explicit float64 conversion → native reduction | 3.44 ms |
| float64 xarray → Tolteca reducer | 7.61 ms |
| int32 xarray → Tolteca reducer | 10.35 ms |

This local run shows about **2.8×** improvement for float64 resident input, or
**3.0×** for integer input including the native adapter's conversion. It supports
offering a native backend, but does not measure imports, file reads, block/plan
construction, fitting, output serialization, or bursts of thirteen acquisition
processes. The Tolteca call includes its xarray result construction; the native
call returns its native result record, with no xarray reconstruction included.
The native operation also computes its frequency grid and finite counts.

Host: macOS 26.5.2 arm64; CPython 3.13.9, Clang 20.1.8 Release, nanobind 3.1,
NumPy 2.5.2, xarray 2026.7.0. The installed editable Tolteca distribution reports
version `0.0.0`. These are working-tree measurements, not release benchmarks.
Three warmups precede 21 timed calls per operation, with alternating order.
Native execution is sequential; the input is already in memory with sample
first and contiguous channel rows. Raw timings and build provenance are in
[results-macos-arm64.json](results-macos-arm64.json).

Reproduce from the C++ workspace with the chosen Kidscpp package directory on
`PYTHONPATH` and Tolteca installed in the consuming Python:

```sh
python kidscpp/design/benchmarks/python-bindings/bench.py \
  tolteca_test_data/data_lmt/toltec/tcs/toltec0/toltec0_131289_000_0001_2025_03_19_12_24_21_tune.nc \
  --output /tmp/kidscpp-binding-timings.json
```
