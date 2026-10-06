# Acquisition/block-data API comparison

Measured October 6, 2026 on local macOS arm64. Both executables use the same
Clang 20 Release build and native dependencies. The saved baseline is the working
state immediately before this API cleanup, including mandatory per-probe scatter
and private fitter sorting. It is **not** the unmodified Git HEAD `3de7271`.

- Baseline executable: `/tmp/kidscpp-before-block-api`, SHA-256
  `1c1901fb141e77279bba8d83904381800a253a296afc5b90ec9d6eb4577f9829`.
- Its preceding working-tree patch was saved at
  `/tmp/kidscpp-before-block-api.patch`, SHA-256
  `ca6d669920e7539398f6de99a68efded1bc000260ea3a55f8e4924b8309d7646`.
- Comparison executable: `build-native/kidscpp` from the current API-refactor
  working tree. No compiler, slide renderer or other task build was running
  during the comparison.

The [runner](../../probes/compare_api_refactor.py) alternated execution order,
discarded one warmup pair, and recorded seven invocations per operation. Every
run wrote a fresh temporary product; inputs were unchanged. Times include
process startup, reading, computation and output. The filesystem cache was warm.

| Operation | Before median | After median | Exact matching arrays/columns |
| --- | ---: | ---: | ---: |
| Latest complete sweep, 633 channels | 32.945 ms | 33.262 ms | 34 |
| Gainlintrend fit, 633 channels | 702.444 ms | 702.463 ms | 30 |
| Header-model solve, 4,096 × 633 | 98.438 ms | 89.073 ms | 43 |

[Raw timings](results-macos.json) are retained. Equality checks cover every
NetCDF variable and fitted ECSV column except `fit_seconds` in the final pair
of products, including NaN positions. Metadata is not exhaustively compared.
This small local run shows no clear regression, but does not establish a
speedup, statistically bounded equivalence, cold-start behavior, thirteen-process
throughput or Python-to-native conversion costs. This checkpoint used owning
`BlockData` for resident Python arrays. The subsequent `BlockView` path borrows
compatible buffers; neither Python construction path was timed here.

```sh
python design/probes/compare_api_refactor.py \
  --before /absolute/path/to/saved/baseline/kidscpp \
  --after build-native/kidscpp \
  --data-root ../tolteca_test_data \
  --output design/benchmarks/block-data-api/results-macos.json \
  --repeat 7
```

Reference inputs are observation 131289's tune and timestream under
`data_lmt/toltec/tcs/toltec0`. Model accumulation length 524288 is explicit.
