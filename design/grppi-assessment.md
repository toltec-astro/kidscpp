# GrPPI assessment for Kidscpp and Citlali

Research dated October 4, 2026. **Retain GrPPI.** No reviewed alternative has demonstrated its complete combination of composable data/task/stream patterns and interchangeable execution backends. Modernizing a backend or fixing the maintained fork is compatible with retaining that abstraction. Replacing it with a parallel loop would remove an important part of the architecture.

This assessment combines the papers, upstream documentation, the installed fork selected by Tula's recipe, and current Kidscpp/Citlali source. It is not a benchmark or a claim that every advertised pattern works on every backend. The comparison distinguishes supplied patterns from operations that a general-purpose task system could implement with additional code.

## What the papers establish

The original [2017 paper, “A generic parallel pattern interface for stream and data processing”](https://onlinelibrary.wiley.com/doi/full/10.1002/cpe.4175), describes an abstraction above execution frameworks, with composition across stream and data computations. Static generic programming keeps user operations visible to optimization while policies select execution. Its image-processing experiments found low average abstraction overhead, but also showed that composition and backend choice affect performance. Those results do not establish overhead or speedup for TolTEC. The architectural lesson is to preserve compositional freedom and measure the selected mapping on our workload.

A later [2024 evaluation, “Performance and programmability of GrPPI for parallel stream processing on multi-cores”](https://link.springer.com/article/10.1007/s11227-024-05934-z), examines throughput, latency, memory, and programming effort. It finds competitive results alongside backend-specific tuning limitations: queue controls, actual thread limits, and more complex compositions need scrutiny. We should test effective behavior rather than equate a concurrency parameter with a hard resource limit. This study does not prove the behavior of our pinned fork or of current oneTBB/FastFlow releases.

The papers describe several generations of work. CUDA/Thrust experiments in the original paper and later research on distributed or advanced streaming patterns must not be presented as supported features of the installed TolTEC package. Current upstream's [public pattern list](https://github.com/jdgarciauc3m/grppi) and the pinned source are the immediate compatibility baseline.

## Full public-pattern and execution inventory

The pinned source is `Jerry-Ma/grppi@12f5c11b1a5ad4a283e313bd1966bfd6446b9e24`, selected by [Tula's recipe](../../tula/spack_repo/toltec/tula/packages/tula_grppi/package.py). Its installed `include/grppi/grppi.h` includes all eleven facilities below. The source was inspected in the local Spack installation; this is stronger evidence of the deployed API than assuming the paper and fork are identical.

| Facility | Contract to retain or explicitly characterize | Pinned source entry point |
| --- | --- | --- |
| Map | Elementwise transformations, including zipped/multiple input collections and iterator/range forms | `map.h` |
| Reduce | Identity plus combiner; empty ranges and parallel reduction order need defined behavior | `reduce.h` |
| Map-reduce | Fused transformation and reduction with multi-input forms | `mapreduce.h` |
| Stencil | Neighborhood-aware transformation with explicit neighborhood access | `stencil.h` |
| Divide-and-conquer | Decomposition, base/termination handling, solving and combination | `divideconquer.h` |
| Pipeline | Generator, typed stages, terminal consumer; empty optional terminates input | `pipeline.h` |
| Farm | Replicated transform or consumer as a composable stream stage | `farm.h` |
| Stream filtering | `keep`/`discard`; changes stream cardinality while preserving item meaning | `stream_filter.h` |
| Stream reduction | Window size, offset between starts, identity and combiner | `stream_reduce.h` |
| Stream iteration | `repeat_until` transform/predicate stage | `stream_iteration.h` |
| Execution context | `run_with` selects another execution policy for a composed operation | `context.h` |

The pinned `map_reduce` returns a reduction result from transformed inputs. Do not infer a keyed distributed shuffle/grouping service from the paper's broader MapReduce description. Similarly, the windowed reduction interface does not establish support for event-time windows, keyed stream partitions, watermarks, or arbitrary stream-processing services.

Beyond names, compatibility includes the following:

- **Execution policies:** sequential, native C++ threads, OpenMP, TBB, and FastFlow types; runtime selection via `dynamic_execution` and static policy calls.
- **Composition:** nested pipelines/farms, data algorithms within stages, and explicit multi-context operations. Enumerate valid combinations instead of claiming arbitrary nesting works.
- **Generic data and callables:** typed stages, iterator/range overloads, multiple input ranges, item ownership and copy/move behavior, and reusable pattern objects.
- **Ordering and resources:** ordered/unordered execution, farm concurrency, queue capacity and blocking mode where supplied, plus TBB tokens. Queue capacity, in-flight blocks, OS threads, and SIMD lanes are different quantities.
- **Lifecycle:** end-of-stream, draining, final partial windows, failures, early stop, and lifetime of callables/captured data. An available API is not proof that exceptions and cancellation are uniformly handled.

Source observations warrant focused tests. The TBB policy's `set_concurrency_degree()` changes a stored degree and token count; that setter alone does not establish a scheduler-wide thread cap. `run_with` takes an execution policy by reference, so its lifetime must cover execution. Some iteration-of-pipeline overloads contain an explicit “Not implemented” assertion. The `discard` helper captures its predicate parameter by reference; constructing a stored stage from a temporary stateful predicate needs a lifetime regression test. These are maintenance tasks for the retained abstraction, not evidence that a replacement preserves semantics.

Tula's [execution wrapper](../../tula/include/tula/grppi.h) exposes supported mode names and dynamic selection. Its current [CMake](../../tula/CMakeLists.txt) enables `GRPPI_OMP` when requested; it does not currently configure TBB/FastFlow backend dependencies. Treat their policy classes in the fork as potential capabilities, not as enabled/tested deployment modes. The [existing GrPPI test](../../tula/tests/test_grppi.cpp) exercises sequential/OpenMP map and unavailable-mode rejection; it does not validate the complete pattern inventory.

## Actual stack usage

Kidscpp's current [solver](../src/kids/timestream/solver.cpp) uses maps for chunk work and spectral work. That is only its current usage, not the shared stack's abstraction requirement.

Citlali's [Lali engine](../../citlali/include/citlali/core/engine/lali.h) declares a `grppi::farm_t` stage, supplies a sequential observation/scan generator returning `std::optional`, and runs that generator through `pipeline(..., run())`, where `run()` returns a farm. [Pointing](../../citlali/include/citlali/core/engine/pointing.h) and [Beammap](../../citlali/include/citlali/core/engine/beammap.h) also compose pipelines and farms; maps occur in processing and mapmaking. Some stage callables are already type-erased at a coarse workflow boundary, which is compatible with statically compiled numerical operations inside them.

The standalone Kidscpp workflow can use the same vocabulary: an explicit input/calibration plan, an owning block source, reduction workers, optional diagnostic stages, and an output sink. Sweep work can parallelize independent tones/models through the same policy interface. PSD needs ordered history across chunk boundaries, so it cannot be added as a stateless per-chunk reduction without a scientific state contract.

## Alternatives and feature parity

The following is a conservative documentation/source comparison, not compiled interoperability testing. “Direct” means the library supplies the named pattern or a close primitive. “Compose” means application/adapter code must reconstruct semantics. Neither means complete GrPPI compatibility. The decisive requirement is retaining the whole abstraction, including backend interchangeability.

| Requirement | oneTBB | Taskflow | FastFlow |
| --- | --- | --- | --- |
| Map/reduce/map-reduce | Direct loop/reduction algorithms; multi-input adaptation | Direct iteration/transform/reduction; multi-input adaptation | Direct parallel-for/map/reduction families |
| Neighborhood stencil | Compose around parallel loops | Compose around index/graph tasks | Direct stencil-reduce family; compare semantics |
| Divide-and-conquer | Compose task groups/recursion | Compose subflows/recursive tasks | Direct `ff_DC` |
| Typed stream pipeline | Direct `parallel_pipeline`/flow graph | Direct pipeline scheduling; payload storage is caller-managed | Direct pipe |
| Farm/replicated stages | Parallel filters/nodes; match per-stage limits | Parallel pipes with bounded lines; match farm semantics | Direct farm/ordered farm |
| Predicate stream filter | Compose conditional/multifunction nodes | Compose stage/control-flow logic | Compose node emission/skip behavior |
| Windowed stream reduction | Compose buffering/window state | Compose window state and dependencies | Compose buffering/window state |
| Per-item repeat-until | Compose loop/feedback state | Compose conditional tasking or stage logic | Compose feedback/worker logic |
| Nested stream/data computation | Supported building blocks; prove ordering and resource bounds | Composable graphs/algorithms; prove data lifetime and bounds | Composable skeletons; prove selected combinations |
| One API switching native/OpenMP/TBB/FastFlow execution | No equivalent supplied switch | No equivalent supplied switch | No equivalent supplied switch |
| Complete replacement established | **No** | **No** | **No** |

For oneTBB, the [pipeline documentation](https://uxlfoundation.github.io/oneTBB/main/tbb_userguide/Working_on_the_Assembly_Line_pipeline.html) supplies serial ordered/unordered and parallel stages with a maximum in-flight token count. Its [flow graph](https://uxlfoundation.github.io/oneTBB/main/specification/source/flow_graph.html) has useful functional, buffering and join/split nodes; [limiter nodes](https://uxlfoundation.github.io/oneTBB/main/reference/source/flow_graph/limiter_node_cls.html) can bound message flow. Those are strong ingredients for an implementation, not the existing multi-backend contract. oneTBB is the most useful backend-modernization candidate to evaluate without first replacing GrPPI.

Taskflow supplies [parallel algorithms](https://taskflow.github.io/taskflow/Algorithms.html) and [pipeline scheduling](https://taskflow.github.io/taskflow/TaskParallelPipeline.html). Its pipeline deliberately leaves data layout to the application, and [conditional tasking](https://taskflow.github.io/taskflow/ConditionalTasking.html) supports control-flow composition. That is attractive for a task-graph application, but reconstructing windows, filtering, payload transport, and policy interchange would be a new adapter project. No workload evidence currently justifies that migration.

[FastFlow](https://github.com/fastflow/fastflow) is the closest of these in named skeleton vocabulary: pipe, farm, map, divide-and-conquer, and stencil/reduction families. It is also already a GrPPI backend. Direct adoption would specialize the stack to its framework; it does not itself supply the same interchangeable native/OpenMP/TBB policies. Its deployment and maintenance benefits over retaining the wrapper have not been demonstrated.

Other credible scientific/runtime projects do not establish full parity either:

| Candidate | Strength | Why it does not justify replacement now |
| --- | --- | --- |
| [HPX](https://docs.hpx.dev/latest/html/why_hpx.html) | Parallel algorithms, futures/dataflow, distributed execution | Can compose substantial functionality, but would introduce a different runtime and require proof of equivalent stream/window/policy contracts. |
| [Kokkos](https://github.com/kokkos/kokkos) | Scientific execution and memory portability across CPU/GPU backends | Valuable for device-resident numerical workloads; not a demonstrated replacement for all streaming patterns. |
| [SkePU](https://skepu.github.io/) | Multi-backend data skeletons, arbitrary-arity maps, stencil operations, managed data movement | Closer to the data-pattern objective, but different container/compiler model and incomplete evidence for the full GrPPI contract. |
| [SkePU Streaming](https://github.com/skepu/skepu-streaming/tree/dev) | A relevant new 2026 development for distributed pipelines | Uses its own deployment workflow and SkePU toolchain. Full in-process pattern parity, adoption, and TolTEC packaging compatibility are unproven. Track rather than prematurely dismiss or adopt it. |
| [stdexec](https://github.com/NVIDIA/stdexec) / C++ execution work | Asynchronous sender/receiver composition | Building blocks for execution, not a supplied complete collection of GrPPI patterns/backends. Experimental library APIs add another migration concern. |
| OpenMP or standard parallel algorithms directly | Familiar execution mechanisms and selected data operations | A loop/task API is not the full uniform pattern abstraction; implementing missing patterns would recreate infrastructure. |

“Widely recognized” is not sufficient by itself. Large ecosystems can improve maintenance prospects, but a change that moves pattern implementation into our own code can increase the maintenance burden. This review is a shortlist assessment, not a proof that no equivalent library exists anywhere.

## Modernize the retained GrPPI integration

1. Inventory the pinned fork against its upstream history and document local patches. Keep a reproducible source identity. Port narrowly justified fixes upstream where feasible, or maintain an explicit patch series with an owner.
2. Add C++23 GCC/Clang coverage for the actual pattern compositions, with sequential/native/OpenMP as the initial deployed set. Test C++26 separately. Avoid introducing API churn merely to replace SFINAE syntax with concepts.
3. Evaluate current oneTBB compatibility in an opt-in build. Use its scheduler controls where appropriate, but verify thread counts and nested behavior under Citlali. Do not infer compatibility from the presence of `parallel_execution_tbb` in the old fork.
4. Report available backends and applied resource configuration. Test queue limits, ordering, cancellation/error draining, callable lifetime, and block memory retention. Explicitly reject unsupported combinations; do not silently switch execution policy after an error.
5. Separate orchestration granularity from SIMD. A GrPPI stage invokes a compiled/CRTP-specialized numerical operation over a sufficiently large block. Do not put dynamic policy lookup or a type-erased call in each sample operation.
6. Measure standalone read/compute/write and embedded Citlali/Tolteca execution, including deliberately slow sources/sinks and uneven workers. Respect serialized NetCDF access across all I/O stages. Start with one parallel level and explicitly budget any nested parallelism.

## Replacement gate

A replacement proposal must provide an executable mapping for the **entire public-pattern inventory**, not merely patterns currently called in Kidscpp. It must also account for the actual supported combinations and limitations of the baseline; preserving a bug is not a requirement.

The evidence must include:

- Complete feature/semantic mapping, identifying native support versus custom compatibility code, including multi-input forms, contexts, and dynamic/static backend selection.
- Sequential/parallel equivalence for data patterns, documented floating-point reduction ordering, stencil boundaries, and divide-and-conquer termination.
- Pipeline/farm/filter/window/iteration combinations with empty input, nonuniform task duration, ordering, partial windows, nested composition, backpressure and bounded memory.
- Caller/capture lifetime, move/copy behavior, error propagation, early termination, resource cleanup, and no hangs after worker or I/O failure.
- Kidscpp standalone and Citlali integration, actual thread budgets, throughput/latency/memory results, and clean/incremental compile costs on supported platforms.
- A maintenance and packaging advantage after counting any replacement adapter code, plus a coordinated migration plan for Tula and Citlali.

Until this evidence exists, retain GrPPI and improve it where the scientific workload demonstrates a problem.
