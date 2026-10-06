# Python parity handoff

Native API checkpoint: **`6875806` on `v3.x`**, October 6, 2026. The independently
installable Tolteca Python implementation remains separate. No change to its
package dependencies or backend selection is required by this checkpoint.

## References and boundaries

- [Acquisition and reduction specification](cross-language-conformance.md):
  normative `kids.reduction/1` behavior and ACQ-01–09.
- [Fitting specification](fitting.md): `kids.fit/1`, gainlintrend, flags, model
  schema and tune handoff. This defines scientific behavior, not a required
  Python class hierarchy.
- [Native API](block-data-api.md) and [optional package](../python/README.md):
  callable C++ operations for a superbuild parity test or an optional backend.
- [Shared fixtures](../tests/conformance): independently specified expected
  results; native-generated output is not the sole Python oracle.

The processing vocabulary remains `BlockIdentify → SweepReduce/TimestreamReduce
→ DataProdOutput`. Python `BlockCreate` can create processing scopes from the
identified index. C++ `read_block` binds received arrays to that index. Opening
the acquisition and block identification are distinct operations.

## Contracts to preserve

1. `BlockIdentify` defines the final probe/dwell intervals in acquisition order.
   Revisited frequencies remain distinct probes. Later reduction must not
   regroup, merge, sort or redetect them. Missing received packets are diagnosed
   without inventing samples or dropping unpaired coordinates from intact data.
2. Every reduced probe has I/Q means and population standard deviations
   (`ddof=0`), with a finite singleton's scatter equal to zero and ordinary
   NaN/Inf propagation. There is no uncertainty-disable option in this contract.
3. Fitting may privately sort paired frequency/I/Q/uncertainty. Both S21 passes
   retain repeated-frequency measurements; only the D21 seed uses temporary
   equal-dwell frequency means. Raw/reduced data and axes retain their order.
4. Completed/ongoing state belongs with the block index. Caller completion,
   successor evidence and the optional 90% coverage heuristic remain distinct.
   A following block confirms completion even when samples were lost. The
   standalone post-sweep invocation confirms the final acquired block; rolling
   callers provide evidence or leave its tail open.
5. Output tone count/order is preserved. Failed fits and invalid inverse results
   retain their rows/channels with flags. Model names and parameter columns are
   data in the model schema; gainlintrend is the only current fitted family.

Python currently puts `n_sweepsteps` in block rows. Native coverage stores the
same declared count as `sweep_coverage.expected_probes`. The parity adapter
compares this explicitly; other shared axis columns and units compare directly.

## Optional native calls from resident Python arrays

```python
from kidscpp import reduce as kr

# index: native BlockIndex with the identified channel and probe tables.
# i/q: float64 C-contiguous arrays, already selected in channels order.
raw = kr.BlockView(index, i, q, channels, blocks=[block])
sweep = kr.SweepReduce()(raw)
```

`BlockView` retains buffer owners without copying I/Q; its Python wrapper copies
coordinate records. Dtype/layout conversions are explicit. Storage must not be
resized while viewed, and inputs must not be written during computation. File
reads return owning `BlockData`. Both use the same native reduction code.

`kidscpp.reduce` loads the Eigen numerical component. `kidscpp.workflow` adds
native I/O, fitting and GrPPI execution. Native CLI options use underscores such
as `--probe_output`, `--model_params` and `--log_level`; hyphen aliases remain.

## Run and extend the parity gate

From the C++ workspace, use the documented `just kids-parity` command with an
installed Kidscpp package and a Python environment containing the independent
Tolteca implementation. See [the gate instructions](../python/README.md#parity-gate).

At this checkpoint the gate passes **13 tests** against the sibling Python
working tree at `d2796ea`: shared axes/units, dwell statistics, channel selection,
real tune blocks and staged rolling files. It also checks native CLI/binding
agreement for fitting and solving; those checks do not establish independent
Python fitting or inverse parity.

Next Python acceptance work is to remove optional scatter/grouping policies
where still exposed, then extend independent comparisons for rolling-status and
packet diagnostics, fitting and x/r inversion. Keep these missing comparisons
explicit. The independent Python package must remain installable without the
optional native backend.
