# Acquisition and block-data API

The native public API separates opened file access, identified acquisition state,
raw block data and scientific operations. These interfaces replace the unreleased
`ToltecReader`, `IndexedAcquisition`, `SweepReduceConfig` and `*Job` interfaces.
The scientific output contract, fitted models and legacy Citlali entry points
remain unchanged. Standalone YAML now uses `schema: kids.reduce/1`.
Multiword CLI options use underscores (`--probe_output`, `--model_params`,
`--log_level`); earlier hyphenated spellings remain compatibility aliases.

## File workflow

```cpp
namespace ki = kids::io;
namespace kr = kids::reduce;

ki::ToltecAcquisition acquisition(tune_path); // std::filesystem::path
const auto index = kr::BlockIdentify(
    {.completion = {.last_block_complete = true}})(acquisition);
const auto block = index.status.last_complete_block.value();
const auto raw = acquisition.read_block(index, block);
const auto sweep = kr::SweepReduce{}(raw);
const auto fitted = kr::SweepFitter{}(sweep);
```

The completion assertion belongs to the acquisition controller's post-sweep
invocation contract. Rolling callers omit it or supply explicit completion
boundaries/coverage policy. Absence of a complete block must be handled before
reading one. `tune_path` names the input NetCDF file.

| Entity or operation | Contains or does |
| --- | --- |
| `ToltecAcquisition` | Owns one serial NetCDF handle and observed extent; exposes metadata and explicit reads |
| `BlockIdentify(config)(acquisition)` | Reads coordinates/header axes and returns `BlockIndex`; reads no detector I/Q |
| `BlockIndex` | Original block, probe and channel tables, sample extent, and `.status` with completion/coverage/packet diagnostics |
| `read_block(index, block, channels)` | Reads one selected block into owned `BlockData`; channel order follows the explicit selection |
| `read_blocks(index, blocks, channels)` | Reads a bounding sample window for selected blocks; selections must follow acquisition order |
| `BlockData` | Owns the original index, selected block/channel IDs, absolute sample range and matching I/Q/time arrays |
| `BlockView` | Borrows the same coordinates and sample arrays for computation; `BlockData.view()` supplies this interface |
| `SweepReduce{}(raw)` | One mean and population standard deviation per identified probe; no grouping, sorting or new boundary detection |
| `TimestreamReduce(config)(raw, solver)` | Validates timestream kind and model/channel ordering, then executes the inverse solve |
| `DataProdOutput(config)` | Writes owned results and their associated index/status to ECSV/NetCDF |

`read(range, channels)` remains the lower-level raw-array read. It returns
`SampleChunk` without identified axes. Array-level `solve_into`,
`solve_timestream` and `fit_channel` remain available for callers that manage
coordinates themselves. `SweepView` and `TimestreamView` retain static CRTP signal
access; the scalar-templated model equations and GrPPI execution are unchanged.

## Selection, coordinates and lifetime

- Functor construction defines behavior. Data selection belongs to the object
  passed to the call. `SweepReduce` has no configuration because both mean and
  population scatter are mandatory.
- `BlockData.channels` names the columns of its I/Q arrays. Its index preserves
  all original input channel rows and their order, even when data selects a
  subset. Selected blocks must be unique and in acquisition order; selected
  channels may be reordered explicitly.
- Frequencies derive from `chan_axis.f_chan + probe_axis.f_sweep`, preserving
  the existing `(tone + center) + (lo - center)` calculation. No caller supplies
  a second tone matrix or LO center to reduction.
- Sweep data must cover every selected probe completely. Missing received
  packets already represented by BlockIdentify remain valid; slicing away part
  of an identified dwell is rejected. Timestream calls may read a bounded chunk
  using the optional `samples` argument without altering the source axes.
- The fitter may sort private paired-data buffers; raw/reduced data and the
  probe axis retain acquisition order. Repeated frequencies stay separate in
  S21 and use temporary per-frequency means only for the D21 initializer.
- `BlockData` owns its arrays and index. Returned records survive closing or
  refreshing the acquisition. Both reducers accept owned data or `BlockView`
  through one implementation. C++ view owners and storage addresses must remain
  valid for the view's lifetime. Callers must not mutate inputs during a call.
  Python retains array owners automatically and exposes read-only array views.
- After `refresh()`, identify again before reading. A process-local generation
  token rejects indexes from another handle or an earlier refresh, including
  equal-length replacements. The token is not serialized scientific metadata.
  This check does not make a read atomic against a concurrent acquisition writer.

## Python and standalone boundaries

The optional installed package exposes the same sequence:

```python
from kidscpp import reduce as kr
from kidscpp.io import ToltecAcquisition
from kidscpp.workflow import BlockIdentify, BlockIdentifyConfig, SweepFitter

with ToltecAcquisition("tune.nc") as acquisition:
    index = BlockIdentify(BlockIdentifyConfig(
        completion=kr.CompletionEvidence(last_block_complete=True)))(acquisition)
    block = index.status.last_complete_block
    if block is None:
        raise ValueError("No completed sweep")
    raw = acquisition.read_block(index, block)
    sweep = kr.SweepReduce()(raw)
fitted = SweepFitter()(sweep)
```

For resident Python arrays, use:

```python
raw = kr.BlockView(index, i, q, channels, blocks=[block])
sweep = kr.SweepReduce()(raw)
```

I/Q must be CPU float64 C-contiguous arrays; incompatible layouts/dtypes are
rejected without implicit conversion. The Python wrapper copies the index and
selected identities, and retains nanobind ndarray handles to the original
buffers. It does not copy I/Q. Optional `time=` uses the same buffer contract;
absent time is `None`. Read-only properties keep the wrapper and input owners
alive even after the original Python variables disappear. Do not resize or
reallocate these buffers while any view exists, or write through another alias
during reduction. Values may be updated between calls; a view is not an
independent copy.

`BlockData(index, i, q, channels, ...)` explicitly copies arrays when independent
storage is wanted. Native file reads move their buffers into owned `BlockData`.
Both paths call the same Eigen implementation with `BlockView`. Direct array
solver/fitter calls still borrow only for the duration of the call. This changes
no arithmetic or GrPPI execution. The pure Python Tolteca package remains
independently installable.

`SweepConfig`, `FitConfig` and `SolveConfig` are plain standalone input/output
configuration records consumed by `run(config)`. They describe file processing;
they do not introduce a scheduler or DAG. CLI operations remain `status`,
`sweep`, `fit`, `solve` and `run`. ECSV/NetCDF output schemas are unchanged.

Python uses `BlockIdentify` and `BlockCreate` to establish DataTree scopes;
C++ binds the same identified axes when reading `BlockData`. Representations need
not be identical. The parity gate explicitly maps Python's new block metadata
`n_sweepsteps` to native `sweep_coverage.expected_probes`; all shared axis columns
and their units remain compared directly. Full independent Python fitting,
inverse, rolling-status and packet-check parity remain separate milestones.
