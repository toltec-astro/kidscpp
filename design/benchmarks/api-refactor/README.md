# API-refactor comparison

Measured October 6, 2026 on local macOS arm64. The baseline executable was saved
from Kidscpp `v3.x` commit `02836a5` before editing. The comparison executable is
the current working-tree build. Both use Clang 20, Release `-O3 -DNDEBUG`, Eigen
3.4 and the same native dependency installation. This compares the API refactor,
not V1 versus V3 or C++ versus Python.

The [runner](../../probes/compare_api_refactor.py) alternates process order, skips
one warmup pair, and records seven invocations per executable and operation.
Every invocation writes a fresh product in a temporary directory; reference
inputs remain read-only. Timings include process startup, input, calculation and
output. Filesystem caches are warm; compiler/browser/test jobs were finished
before these measurements.

| Operation | Baseline median | Refactored median | Exact matching arrays/columns |
| --- | ---: | ---: | ---: |
| Latest complete sweep, 633 channels | 32.011 ms | 32.132 ms | 34 |
| Gainlintrend fit, 633 channels | 699.409 ms | 698.054 ms | 30 |
| Header-model solve, 4,096 × 633 | 74.809 ms | 75.450 ms | 43 |

[Raw timings](results-macos.json) are retained. The final before/after product
pair is compared for every operation: all NetCDF variables and all fitted ECSV
columns except nondeterministic `fit_seconds`. NaN positions must match too.
This check does not compare all metadata or the output of every timed run.

The results do not establish a speedup or a statistically bounded performance
equivalence. In particular, the short sweep/solve durations are sensitive to
startup and I/O variation. No cold-start, thirteen-process, distinct-ROACH-file,
or telescope-throughput conclusion follows from this small local comparison.

To reproduce from the Kidscpp repository using a Python environment containing
NumPy, Astropy and netCDF4:

```sh
python design/probes/compare_api_refactor.py \
  --before /absolute/path/to/baseline/kidscpp \
  --after build-native/kidscpp \
  --data-root ../tolteca_test_data \
  --output design/benchmarks/api-refactor/results-macos.json \
  --repeat 7
```

The inputs are observation 131289's tune and timestream under
`data_lmt/toltec/tcs/toltec0`. The solve supplies model accumulation 524288
explicitly. The runner uses the legacy CLI spelling so the same command works
with both executables; the current canonical spelling is
`--model-params-accumlen`.
