# Optional Python interface

Kidscpp can install a `kidscpp` Python package alongside its CLI and C++
libraries. Nanobind calls the **same compiled production functions** used by the
CLI. This directory contains bindings and tests, not a third implementation of
the numerical algorithms. Tolteca retains its independently installable Python
implementation; it does not depend on this package.

`KIDS_BUILD_PYTHON=OFF` is the default. The ordinary C++ build does not discover
Python or nanobind. Importing `kidscpp` loads the Eigen reduction core; importing
`kidscpp.io` or `kidscpp.fitting` also loads the native workflow dependencies.

## Build and activate

Use the existing Kidscpp CMake dependency environment and select the Python
interpreter that will import the extension. The additional requirements are
CPython >=3.10, development headers, nanobind >=2.12 and NumPy >=1.23. Binding
tests also require pytest and PyYAML. Dependencies are externally managed;
CMake does not install or download anything.

From the Kidscpp repository, with those dependencies already installed:

```sh
cmake -S . -B build-python \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="<existing native dependency prefixes>" \
  -DCMAKE_INSTALL_PREFIX="$PWD/build-python/install" \
  -DKIDS_BUILD_PYTHON=ON -DKIDS_BUILD_TESTS=ON \
  -DPython_EXECUTABLE="<absolute path to the consuming Python>"
cmake --build build-python -j4
ctest --test-dir build-python --output-on-failure
cmake --install build-python
```

Nanobind can be installed in the selected Python environment, discovered through
`CMAKE_PREFIX_PATH`, or selected explicitly with `nanobind_DIR`. The minimum
supported nanobind 2.12 and nanobind 3.1 have both been tested.

The package is installed under
`<prefix>/<libdir>/python<major>.<minor>/site-packages`. Override
`KIDS_PYTHON_INSTALL_DIR` for a different relative destination. Activate that
directory in the **consuming environment**, for example:

```sh
export PYTHONPATH="<prefix>/lib/python3.13/site-packages${PYTHONPATH:+:$PYTHONPATH}"
python -c 'import kidscpp; print(kidscpp.build_info())'
```

This installs no files into Tolteca's environment. A managed environment may use
a `.pth` file or its usual module/view activation instead. The interpreter minor
version, architecture and native library environment must match the build.
This initial component uses the regular CPython ABI; it does not promise abi3,
free-threaded Python, relocatable wheels, or standalone distribution of the
native shared libraries. Nanobind is needed at build time, not runtime.

Spack exposes the same component as `kidscpp+python`; its default is `~python`.
It uses Spack's Python and platform site-packages location. Until this work is
released and the recipe's pinned revision advances, use a Spack development
spec pointing at this checkout. A complete `+python` Spack concretization/build
is a separate packaging gate; the CMake builds described here are verified.

## Interface and ownership

| Module | Operations |
| --- | --- |
| `kidscpp.reduce` | Index samples; construct block/probe/channel tables; inspect completion and packet gaps; run `SweepReduce`; carry model schemas; construct `TimeStreamSolver`; solve I/Q to x/r |
| `kidscpp.io` | Context-managed TolTEC NetCDF reader, explicit refresh, raw sample windows, header and ECSV model-parameter tables |
| `kidscpp.workflow` | `BlockIdentify`, `SweepReduce`, `SweepFitter`, `TimestreamReduce`, `DataProdOutput` |
| `kidscpp.fitting` | Gainlintrend channel fitting and complete sweep fitting, diagnostics/flags, explicit GrPPI execution settings |

`kidscpp.contract_version` is `kids.reduction/1`. `build_info()` supplies the
native version, Git revision/state, compiler, index width and available Spack
build provenance. Consumers should check the scientific contract and required
operations before selecting a backend; a successful import alone is not a
scientific compatibility check.

Numerical operations borrow **CPU NumPy arrays** without hidden copies:

- I/Q and tone matrices: float64, C contiguous, `(sample, channel)` or
  `(block, channel)`. Reduced arrays use `(bin, selected channel)`.
- LO and channel-fit inputs: contiguous float64 vectors. Packet counters:
  contiguous uint32 vectors. Convert deliberately with `np.ascontiguousarray`.
- Read-only inputs are supported. Inputs must remain unmodified by other
  threads until the call returns. Numerical calls release the GIL. Array-level
  operations borrow buffers for the call; `BlockView` retains their owners for
  its lifetime. Do not resize or reallocate those buffers while a view exists.
- Tables, options and model-parameter records are immutable records.
  Constructors copy configuration arrays. Owned numerical outputs expose
  read-only NumPy views that keep their C++ owner alive, even after the original
  Python record is collected. STL vectors/maps become Python copies.
  Table identity columns require the native Eigen index dtype (`np.intp` in
  these builds), and tone-mask columns use bool; floating identity columns
  are rejected rather than silently rounded or truncated.
- NetCDF calls through this binding keep the GIL. An acquisition and its bound
  blocks share one file handle; explicit `close()` or context exit closes it.
  Loaded results survive close/refresh. A refreshed reader needs newly identified blocks. This is not a guarantee
  that other NetCDF bindings or an acquisition writer are synchronized.
- Native scientific failures raise `ReductionError` (a `ValueError`) with a
  stable `.code`: `shape`, `selection`, `frequency`, `calibration`,
  `normalization`, or `input`. Binding dtype/layout violations raise `TypeError`.

The array boundary uses explicit NumPy layout checks and an `Eigen::Map` into
the borrowed storage. Arithmetic stays in the existing Eigen implementations.
We avoid automatic `Eigen::Ref` stride conversions, which can hide allocations.

For already resident Python data, construct block data from an identified native
`BlockIndex` (with channel and probe tables) and matching arrays:

```python
import numpy as np
from kidscpp import reduce as kr

def reduce_block(index, block_id, i, q, channels):
    raw = kr.BlockView(index, np.ascontiguousarray(i, dtype=np.float64),
                      np.ascontiguousarray(q, dtype=np.float64), channels,
                      blocks=[block_id])
    return kr.SweepReduce()(raw)
```

`BlockView` retains the I/Q buffers without copying them. The explicit
`np.ascontiguousarray` conversion above allocates only when dtype/layout require
it; the binding rejects implicit conversions. Coordinate records and selected
identities are copied into the Python wrapper so they remain stable. Its `.i`,
`.q` and optional `.time` properties expose read-only views, retaining the wrapper
and original owners. Values changed through another alias before a call are
visible; concurrent writes during a call are forbidden.

Native `block.read()` returns `BlockData`, moving the read buffers into owned
storage. `BlockData(index, i, q, channels, ...)` is also available for an explicit
independent copy. Both types feed the same `SweepReduce` and `TimestreamReduce`
implementations; reduced outputs own their storage. No Python installation
needs a native extension unless this optional backend is selected.

Each identified probe produces one row in its existing order, always including
`std_i` and `std_q` (population standard deviations). There is no grouping or
uncertainty-disable option; later visits to the same frequency stay separate.

For a tune file whose last block the caller knows has finished:

```python
from kidscpp import reduce as kr
from kidscpp.io import ToltecAcquisition
from kidscpp.workflow import BlockIdentify, BlockIdentifyConfig, SweepFitter

with ToltecAcquisition("tune.nc") as acquisition:
    blocks = BlockIdentify(BlockIdentifyConfig(
        completion=kr.CompletionEvidence(last_block_complete=True)))(acquisition)
    block = blocks.last_complete
    if block is None:
        raise ValueError("No complete block is available")
    raw = block.read()
    sweep = kr.SweepReduce()(raw)
fitted = SweepFitter()(sweep)
print(fitted.model_params.model.name, fitted.model_params.fit_flags)
```

Do not assert completion merely because a file exists. Rolling callers use
explicit completion evidence or opt into the documented coverage heuristic.
Use `block.read(channels=[5, 0])` to select/reorder raw columns;
the original index retains all input channel/probe rows. `blocks.read_blocks` supports
multiple blocks in acquisition order. No tone matrix is supplied to the reducer:
frequencies derive from the identified axes. Refresh requires a new index before
further reads. Already-read block data survives close/refresh.

`blocks` and its selected blocks retain the native acquisition state. Dropping
Python variables does not close a source still needed by a block. Explicit
`acquisition.close()` or exiting its `with` scope disables all associated file
reads; loaded raw/reduced arrays remain usable. Refresh requires new bound
blocks; old metadata stays unchanged. `blocks.index` exports a detached copy of
the otherwise read-only bound index. Low-level `acquisition.identify_index()`
and checked `read_block(index, id)` remain available for index-based consumers.

`blocks.last` and `blocks.read(block=-1)` select the last observed block, which
may be ongoing. `blocks.last_complete` and `blocks.ongoing` return a block or
`None`. Empty collections reject last-block reads. `blocks[-1]`, `len(blocks)`
and iteration are also supported. Block properties include `id`, `samples`,
`data_kind`, `status`, `index` and `info`. Blocks have no public constructor
accepting a separately supplied acquisition/index/ID.

Model parameter names, units and count are carried by `ModelSchema`; the Python
adapter does not invent fitted-parameter columns. Unknown schemas can be stored
and inspected. Evaluation/fitting currently supports gainlintrend only.

Model parameters belong to a block. Use
`block.model_params()` for its header model, or
`block.bind_model_params(table)` for an ECSV/resident table. The
returned `ModelParamsTable.block` names the input block to which it applies,
not the earlier sweep that produced the model. Header slot defaults to the
block ID; an optional `header_slot=` override is explicit. Unused header slots
can be inspected without binding using `read_model_params_header(slot)`.

Construct `kr.TimeStreamSolver(model_params, channel_ids)` once per block.
`TimestreamReduce` takes `BlockData` or `BlockView` for one timestream block and
its solver, checks block/acquisition and channel identity, and adds explicit
GrPPI execution. Reuse that solver across the block's chunks. After refreshing
the acquisition, identify and bind again. Direct `solver(i, q, normalization)`
calls remain available with unbound tables for resident-array math.
`DataProdOutput` writes reduced sweeps or fitted
reports; its `timestream()` writer supports chunked append/finalize.

`kidscpp.reduction` remains an import alias during migration. The unreleased
`SweepPlan`/`prepare_sweep`, `IndexedAcquisition` and `SweepReduceConfig` APIs
are removed. Use `BlockIndex` with `BlockData` or `BlockView`. Standalone YAML uses
`kids.reduce/1`. The serialized contract remains
`kids.reduction/1`: existing NetCDF field names and exception code `calibration`
remain wire-compatible even though the API uses model-parameter vocabulary.

## Parity gate

The tests have three distinct meanings:

1. `python/tests`: invoke the bound native operations using the independent
   acquisition/sweep/solve fixtures and archived fitting references already
   checked by C++. Also check array conversion, ownership and errors. These
   tests require no Tolteca installation or reference NetCDF files.
2. `tests/python_parity`: import the independently installed Tolteca. Compare
   available LO reset detection and dwell reduction, then all axis columns,
   units and both sweep blocks from the real 131289 tune. Reversed channel
   selection, short/revisited dwells, uncertainty and nonfinite values are
   included. Staged acquisition files also compare both implementations from an
   empty file through two sweeps with missing records, with unwritten or filled
   spare headers. C++ results are not fed back as expected Python answers.
3. The same installed-consumer gate checks native fitting and header solving
   against the installed CLI, including ECSV schema/flags/order and GrPPI thread
   agreement. These are adapter checks, not independent Python algorithm parity.

From the C++ workspace (parent of this repository):

```sh
just kids-parity \
  "<Python with Tolteca, pytest, PyYAML, NumPy, Astropy and netCDF4>" \
  "<Kidscpp prefix>/lib/python3.13/site-packages" \
  "<tolteca_test_data root>" \
  "<Kidscpp prefix>/bin/kidscpp"
```

The gate verifies that the requested installed package was imported. Missing
Tolteca, data or native artifacts fail; they do not turn into successful skips.
It is separate from either package's normal installation/tests.

**Remaining Python conformance work:** the current Python checkout has no
matching isolated operations for the full rolling-status/packet contract,
calibrated x/r inversion, or this fitting
contract. Shared native fixtures cover these operations, but that does not
establish Python parity. Extend this gate as those Python operations become
available. Tolteca backend selection and packaging remain separate Python work;
this change does not silently route any Tolteca calculation to C++.

The [resident sweep benchmark](../design/benchmarks/python-bindings/README.md)
measures both zero-copy float64 calls and explicit int32 conversion. It is a
kernel/interface measurement, not an acquisition-process latency claim.
