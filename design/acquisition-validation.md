# Acquisition validation after the BlockIdentify refactor

The API refactor is checkpointed as `fd4c558` on Kidscpp `v3.x`. The follow-up
adds executable integration gates without changing the scientific kernels or
modifying the separate Python/Tlaloc repositories.

## Incremental BlockIdentify and sweep parity

The existing installed-package gate now includes two staged-file cases, for
15 passing tests in total. Each case observes five file states: empty, first
dwell in progress, first sweep finished with losses, second sweep in progress,
and second sweep finished with losses. Only the acquisition dimension grows;
the two header slots remain fixed. One case leaves future slots at fill values;
the other prepopulates them, matching current Tlaloc creation behavior.

Independent Python/C++ comparisons cover every block/probe/channel column and
unit and every available sweep mean, frequency and standard-deviation array.
The checks also guard against eager Python I/Q reads during identification.
Old native snapshots remain unchanged after refresh.

The [hand-written fixture](../tests/conformance/rolling-file-v1.yaml) separately
checks native completion sources, caller evidence, likely-complete coverage,
packet loss, and the ongoing/last-complete block. A dropped dwell-end record
reduces coverage but cannot establish a within-probe packet gap; the test checks
that distinction. The core packet fixtures additionally cover uint32 wrap,
duplicate/backward counters and explicit mixed-block boundaries.

Run the existing workspace `just kids-parity` recipe with the installed package,
reference data and CLI, as described in [python/README.md](../python/README.md).
The optional native backend remains independent of Tolteca installation.

### Remaining Python contract work

| Capability | Current cross-language gate |
| --- | --- |
| Acquired block bounds; channel/probe columns and units | Compared independently, including staged files and missing records |
| Received-sample sweep arithmetic and uncertainty | Compared independently |
| Rolling completion evidence/status | Native hand-written fixture only; Python has no matching public operation yet |
| Packet continuity diagnostics | Native hand-written fixture only; Python has no matching public operation yet |
| Independent nonlinear fitting / model inverse | Native fixture and binding/CLI checks; no independent Python equivalence claim |

The Python task can implement those missing status operations against
`acquisition-v1.yaml` and `rolling-file-v1.yaml`. Completion remains separate
from sample coverage; the 90% heuristic is opt-in evidence, not automatic file
completion. Repeated same-kind/LO blocks still need explicit boundaries when
the recorded format cannot disambiguate them.

The new test also exposed and corrected the Python usage example: use the
identified channel-axis tone rows when calling `SweepReduce`, rather than the
raw two-slot header array during a one-block snapshot.

## Tlaloc model handoff

The [round-trip runner](../tests/tlaloc_consumer/roundtrip.py) invokes the actual
Tlaloc `scripts/reduce-kids.sh` adapter and compiled production
`ToltecTuneReport`, `ToltecModelWire` and `ToltecModelHeader` classes. It verifies:

1. A first-block-only file is fitted as block 0, retaining all 633 tone rows.
   One detector is deliberately made unusable; its flagged row survives.
2. The recorded previous model occupies header slot 0; the first fitted report
   passes through ECSV ingestion and the repeater schema protocol into slot 1.
3. A second completed block is fitted by the next ordinary adapter invocation,
   selecting block 1 without explicit block-selection flags. Its input tones
   follow the first report's refined frequencies, rounded to the controller's
   488.28125 Hz DAC spacing in the fixture.
4. The final report replaces the same `{file_stem}.ecsv` and handoff symlink.
   It does not overwrite either historical model slot in the input file.
5. A later invalid-input failure leaves the published handoff bytes intact.
6. An unfamiliar model with three parameters, a long parameter name and units
   survives the same ECSV/wire/NetCDF/native-readback path. An attempt to evaluate
   that unknown model is rejected.

This is a controlled file/transport integration test. Recorded detector arrays
are replayed with an injected refined probe axis; they are not measurements of
a detector response to newly uploaded tones. The test does not invoke the full
controller, database, networking or DAC/LUT upload, nor claim hardware readiness.
The current controller prepopulates both model slots at creation, then updates
slot 1 after the first fit; only acquired samples determine block existence.
Model column count/names and tone count remain fixed within an open file.

The existing Tlaloc non-hardware suite also passes all four tests, including
layout-change rejection, malformed report rejection, adapter failure/delegation
and legacy ingestion. Its pre-existing working-tree changes were not committed
or altered by this Kidscpp work.

Configure the optional cross-repository gate using the same dependency prefixes
and compiler as the installed native build:

```sh
cmake -S tests/tlaloc_consumer -B build-native/tlaloc_consumer \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_PREFIX_PATH="<native dependency prefixes>" \
  -DTLALOC_SOURCE="<absolute path to tlaloc>" \
  -DKIDS_TEST_TLALOC_ROUNDTRIP=ON \
  -DKIDSCPP_PYTHON="<consuming Python interpreter>" \
  -DKIDSCPP_PACKAGE_ROOT="<installed site-packages>" \
  -DKIDSCPP_CLI="<installed kidscpp executable>" \
  -DTOLTECA_TEST_DATA_ROOT="<tolteca_test_data checkout>"
cmake --build build-native/tlaloc_consumer
ctest --test-dir build-native/tlaloc_consumer --output-on-failure
```

Python needs the installed Kidscpp bindings, NumPy, Astropy and netCDF4. The
existing ECSV-only consumer remains available without enabling this option.
The CTest gate writes `acquisition-validation.json` in its build directory.

## Concurrency measurement

The [13-process benchmark](benchmarks/acquisition-13/README.md) uses distinct
reference inputs and records stage timings, child CPU time and peak resident
memory. Only 11 ROACH tune files exist for reference observation 110248, so the
13-input set adds one later ROACH-0 tune and one ROACH-11 target sweep. It is not
presented as a complete 13-ROACH observation. The unrelated 130764 ROACH-11 tune
was excluded because its declared `NumSweepSteps` fails native validation.
