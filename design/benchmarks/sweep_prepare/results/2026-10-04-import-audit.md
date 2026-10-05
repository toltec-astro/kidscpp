# Import cost audit — October 4, 2026

The approximately 1.7-second import cost is mostly scientific dependency
initialization, amplified by eager imports in Tolteca/Tollan. A bare Python
process takes approximately 26 ms on this host. The current preparation
benchmark therefore does not establish an inherent Python startup floor of
1.7 seconds.

## Fresh-process measurements

Nine trials per case, shuffled and run sequentially with the same Python
3.13.9 environment and numerical thread limits as the preparation experiment.
No input file is opened and no sweep is reduced. These are uninstrumented
timings; a separate process produces the detailed import trace.

| Measurement | Median |
| --- | ---: |
| `python -S -c pass`, launch through exit, without site initialization | 17.4 ms |
| `python -c pass`, launch through exit, normal environment | 26.3 ms |
| NumPy import in the full preparation import sequence | 37.2 ms |
| xarray import after NumPy | 329.0 ms |
| netCDF4 import after NumPy/xarray | 17.3 ms |
| Tolteca imports after the scientific stack | 1,319.6 ms |
| Complete scientific + Tolteca import block | **1,702.9 ms** |

The first two rows are separate process baselines, not components of the
import-block timer. Per-phase medians need not add exactly to the total median.
The full import block ranges from 1,694.8 to 2,380.2 ms; the slowest trial was
the first public-import trial. Background activity and CPU placement are
uncontrolled. These are fresh interpreters with warm OS caches, not cold-boot
measurements. Existing bytecode caches can be read, but new ones are not
written (`PYTHONDONTWRITEBYTECODE=1`).

The scientific-only process spends a median 384.9 ms in imports and 466.3 ms
from launch to exit. The complete import-only process takes 1,903.9 ms from
launch to exit. Its remainder includes launch, standard-library setup,
reporting, and teardown; these components are not separately instrumented.
Calling all of that remainder interpreter startup would be incorrect.

The scientific-only case has 812 modules in `sys.modules`; the full case has
2,057. Importing `SweepReducer` directly from
`tolteca_datamodels.toltec.kids.sweep` still loads 2,057 modules and takes a
median 1,731.5 ms including the same scientific imports. Changing only the
caller's import spelling does not bypass parent-package initialization.

## Which imports cause the extra work?

The separate `-X importtime` run records 1,327.1 ms for the Tolteca import after
NumPy, xarray, and netCDF4 have already loaded. These rows describe disjoint
parts of that trace; nested dependency times in the explanation are included
in their row, not additional costs.

| Import chain triggered by Tolteca | Trace cumulative time | Cause |
| --- | ---: | --- |
| `kids.timestream` → `tolteca_kidsproc.analysis` | 609.6 ms | `kids/__init__.py:26` eagerly imports timestream support. Its PSD import initializes the analysis package, whose `__init__.py:5` also imports D21. D21 imports `scipy.signal` (564.2 ms including its dependencies). |
| `kids.blocks` → Tollan xarray accessors | 356.1 ms | `tollan/accessor/xarray/units.py:39` imports `dask.array` (338.6 ms) for a runtime array-type check. Dask computation is not used in this NumPy-backed preparation experiment. |
| Toltec filepath/types/metadata → configuration/YAML | 185.5 ms | `tollan/utils/yaml.py:31` imports `astropy.coordinates.BaseCoordinateFrame` for serialization support. Coordinates contributes 153.7 ms here. |
| Observation specification and generic filepath initialization | 172.6 ms | LMT filepath, Pydantic, and file helpers load; `tollan.utils.file` eagerly imports `astropy.utils.data.get_readable_fileobj` even for consumers needing a path helper. |

Elsewhere, xarray's 327.0 ms in this trace includes 257.2 ms attributed to
pandas. Thus xarray's own module body is not consuming the whole interval.

Summing **self** time across `tolteca_datamodels`, `tolteca_kidsproc`, and
`tollan` gives approximately 66.0 ms. Self time excludes nested imports but
includes module initialization and any setup performed there. Most measured
time is charged to third-party dependencies. Our import structure determines
which of those dependencies must initialize before a sweep can be prepared;
it is not time spent running the numerical reducer.

## Changes to measure next

1. Make sweep preparation a lightweight import boundary. Avoid eagerly
   importing timestream/PSD/D21 through package exports; preserve accessor
   registration needed by the sweep path and existing public API semantics.
   A direct submodule import at the caller alone is insufficient.
2. Load Dask-specific unit handling when a Dask array is actually used. Keep
   support for lazy Dask arrays rather than deleting it; validate both the
   NumPy and Dask paths after changing their import boundary.
3. Initialize specialized YAML coordinate representers on demand, and split
   simple path helpers from richer file-reading helpers. Preserve scientific
   serialization, units, and time support.
4. Repeat the real file-to-prepared-array benchmark and 13-process bursts.
   Include all checks required before calibration acceptance in the final
   comparison. If those checks require D21/SciPy, deferring their import will
   not remove its cost from the full acquisition path.

These trace intervals are attribution, **not measured savings from patches**.
Dependencies overlap, so another required import can pull a deferred library
back in. No production Python source was changed in this audit. The native
standalone path remains useful, but compare it against a deliberately lean
Python path before using initialization cost to settle the fitter's language.

## Reproduce

From the Kidscpp repository root:

```sh
../../python/toltec_astro_dev/.venv/bin/python \
  design/benchmarks/sweep_prepare/import_audit.py \
  --output design/benchmarks/sweep_prepare/results/local-import-audit.json
```

[Raw trials and parsed trace](2026-10-04-import-audit.json),
[original importtime output](2026-10-04-import-audit.importtime.txt), and
[measurement script](../import_audit.py) accompany this report. This is the
same development Mac/environment as the preparation report, not a deployment
host or a guarantee of acquisition latency.
