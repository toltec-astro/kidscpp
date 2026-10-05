# Shared compiled-core alternatives (superseded proposal)

The current recommendation is [independent NumPy and Eigen implementations
with cross-language conformance tests](cross-language-conformance.md).
The material below records the explored compiled-core alternative, not an
implementation requirement. The generic proof works, but does not justify
replacing established library reductions with a common arithmetic framework.

The shared preparation layer must support an ordinary Python source build
when a wheel is unavailable. A suitable C++ compiler, Python development headers,
and the package build backend are acceptable requirements; installing the
full Kidscpp C++ dependency stack is not. Prebuilt wheels remain convenient
but are not the foundation of this installation promise.

The current preferred architecture is **standard C++ with no Eigen dependency
in the shared core**. Keep bookkeeping records and options simple; template
the operations whose scalar, view or arithmetic implementation needs to vary.
Tolteca's small extension instantiates the algorithms with ordinary C++ values
and buffer accessors. Kidscpp supplies an Eigen adapter and instantiates the
same algorithm with Eigen types. GrPPI remains in the surrounding driver.

This supersedes the earlier assumption that an easy Python source build must
force shared algorithms into C. A [small compiled proof](prototypes/generic-reduction/README.md)
demonstrates a single mean/stddev algorithm with scalar and Eigen-array
instantiations. It establishes feasibility and checks limited correctness;
performance, full reduction semantics and release packaging remain unproven.

## Scope and interfaces

| Layer | Responsibility | Dependencies |
| --- | --- | --- |
| Portable bookkeeping | LO/run detection, validated probe spans, grouping/selection plans, channel identities, frequency conventions and acquired counts | Standard C++ value types; no scientific-library dependency |
| Generic numerical preparation | Apply the plan to I/Q means, population stddev, masks and valid counts | Templates over only the needed values/views/operations; standard-only default instantiation |
| Python binding | Buffer validation, ownership, error translation, GIL release around native work | CPython C API compiled as C++, or a Cython-generated C++ wrapper |
| Python presentation | Existing configurations, xarray/DataTree and Astropy views | Existing Tolteca scientific stack |
| C++ adapter | Typed owners/views and integration with models/fitting | C++23, Eigen and existing scientific components |
| Execution driver | File/chunk traversal, task partitioning, GrPPI policies and output | The full native application stack |

Start with fixed supported representations: int32 raw samples, float64
accumulation/results, explicit strides and integer identities. A compact
binding API should use buffers plus lengths/strides, simple state, caller-provided output
and scratch space, and status codes. Use fixed-width integers for persisted
identities and documented count/range limits. Validate once at batch entry.
There are no Python objects, Eigen types, file handles, global thread pools,
or exceptions crossing this boundary.

Keep the `AcquisitionIndex`, probe rows, and `SweepPlan` semantics from the
[shared preparation design](shared-preparation-core.md). Core functions operate
on their plain fields; C++ and Python provide suitable owning containers.
Size-query/fill operations or bounded caller buffers avoid requiring a custom
allocator framework. If a buffer fills during incremental indexing, consumed
input and emitted rows must be unambiguous so the caller can resume safely.

Do not force model autodiff or every resonator-fitting operation into C merely
because indexing is dependency-free. Critical C++ templates/CRTP can remain in model
and fit components. Exposing those heavier capabilities to Python has its
own packaging requirements; basic indexing must not depend on them.

## What Eigen reuse actually means

An `Eigen::Map` provides an Eigen view of existing storage. It does not turn
the implementation of a called C function into an Eigen expression, nor let
Eigen fuse surrounding expressions through that call. Eigen expression
optimization applies where the compiler sees the templated expression tree.
See [Map](https://libeigen.gitlab.io/eigen/docs-nightly/group__TutorialMapClass.html)
and [lazy evaluation](https://libeigen.gitlab.io/eigen/docs-nightly/TopicLazyEvaluation.html).

There are three valid ways to share numerical implementation:

1. **Eigen-independent C++ templates (preferred candidate):** the common
   algorithm names only dependent values/operations. Kidscpp includes Eigen
   in an adapter and passes compatible arrays/views or a small operations
   policy. Python compiles a standard-only instantiation. Both compile the
   same scientific algorithm; Eigen instantiation is not needed in the Python
   build. Ordinary instantiation is often sufficient without explicit template
   specialization or additional CRTP.
2. **Shared C kernel:** both hosts call the same buffer-based loop. Eigen may
   own the native buffers, while the C compiler optimizes the loop. This is a
   reasonable candidate for segmented sums and two-pass variance; its SIMD,
   numerical behavior and speed must be measured rather than inferred from
   the surrounding Eigen types.
3. **Shared Eigen-dependent C++ kernel:** both the standalone build and Python extension
   compile the same templated implementation. The Python wrapper accepts
   concrete supported dtypes/layouts, maps their buffers and dispatches once
   per batch. Templates and Eigen expressions stay inside C++; Python does
   not need to express template arguments. A C ABI can expose a concrete
   instantiation, but does not remove its C++/Eigen build requirements.

The existing [timestream benchmark](benchmarks/timestream/README.md) already
uses the third arrangement: Python and the native executable call the same
compiled Eigen kernel. It establishes reuse, not an independently installable
release package. Its local build still uses a C++ compiler and installed Eigen.

If an Eigen-based Python extension proves necessary, bundle a pinned header dependency
in the source release and isolate the numerical component from Tula, GrPPI,
Ceres and file I/O. Eigen is header-only for these operations; a source build
still requires a suitable C++ compiler and runtime. Use the lowest language
baseline actually needed by this component, without lowering the full native
application's C++23 baseline. Setuptools supports C++ extension builds directly;
see its [extension guide](https://setuptools.pypa.io/en/latest/userguide/ext_modules.html)
and [Eigen's build introduction](https://libeigen.gitlab.io/eigen/docs-nightly/GettingStarted.html).

For the preferred first arrangement, avoid writing a replacement linear algebra
library to emulate Eigen. Simple arithmetic works with both scalars and Eigen
arrays; keep differences in shape access, casting and workspace management
in small adapters. Introduce an operations policy only for concrete needs.
The contract must distinguish elementwise multiplication from matrix products,
define ownership/materialization and aliasing, and constrain supported math
operations. Consume expressions before borrowed operands expire. A scalar
accessor loop over Eigen storage alone does not activate Eigen's packet
evaluation; array expressions in the Eigen instantiation can retain it.

Specialize narrow primitives only when measurement justifies it. Replacing
the entire reducer with an Eigen specialization would create a second
algorithm to maintain. For model/autodiff kernels, use scalar-generic math
where appropriate; fitting-library types belong in the host adapter.

Do not promise all three of C-only source compilation, mandatory reuse of
Eigen implementations, and no alternative numerical implementation. If
C-only compilation is mandatory, either select a shared C kernel or make the
C++ engine an additional capability. A NumPy fallback would be another
production implementation requiring equivalence tests, even with one shared
indexing/grouping plan.

Before freezing the numerical interface, compare standard-only and Eigen instantiations
of the planned sweep reduction and the existing I/Q-to-x/r transform. Measure
real-data kernel time, allocations and numerical agreement, then source-build
time/requirements and fresh 13-process latency. Keep one shared scientific
algorithm; backend-specific primitive operations need independent equivalence
checks. Benchmark alternatives need not become permanent backend abstractions.
Model/autodiff templates remain in C++;
SciPy-based diagnostics remain in the Python workflow unless separately justified.

## Reusing the same code with Eigen and GrPPI

For any numerical operation selected for C, an Eigen adapter passes valid
matrix storage, dimensions and strides to the C kernel. It writes to
caller-owned output buffers, which can be Eigen matrices in C++ and NumPy
arrays in Python. No conversion to an Eigen
expression tree is necessary to reuse storage. A C API still needs explicit
layout/alias checks; zero-copy access is not automatic for arbitrary slices.

A GrPPI callable can invoke the selected C or C++ kernel for each channel tile
or group of complete probe spans. Each task receives immutable inputs, its own scratch,
and a disjoint output region. The kernel remains serial and reentrant; GrPPI
chooses execution policy outside it. There is no per-sample language callback.
Native C loops can be vectorized, and native LTO can remove small adapter
costs where supported, but neither performance nor inlining is assumed without
measurement. The binding overhead is amortized over a batch or substantial tile.

Chunking needs a scientific contract:

- Indexing LO chunks carries the previous LO, pending dwell start/count,
  current block/step identity and absolute sample offset. A chunk boundary
  must not invent a probe or block. End-of-input finalizes the pending dwell.
- Initially schedule complete probe spans or channel tiles so a dwell's mean
  and variance retain the existing two-pass definition and summation order.
  A partial final acquired dwell is still a complete *observed* span.
- If streaming later splits a dwell, define the accumulator and merge rule
  explicitly. Averaging chunk means is wrong for unequal counts, and merging
  count/mean/M2 states can change floating-point rounding relative to the
  current two-pass implementation. That requires numerical validation.
- Keep physical probe dwells distinct from bins that intentionally aggregate
  revisited frequencies. The plan provides that mapping for every caller.

Thus the same numerical function can run once from Python, repeatedly in a
C++ loop, or inside GrPPI tasks. The scheduling implementation is not duplicated within
the portable core.

## Python build choices

A direct CPython extension compiled as C++ is attractive for a handful of batched functions. It
can use Python's [buffer protocol](https://docs.python.org/3/c-api/buffer.html)
to receive supported NumPy/memoryview storage without using NumPy's C API or
requiring NumPy headers to compile the binding. Check format, byte order,
shape, alignment, strides and mutability, and keep each exported buffer alive
for the native call. Python can allocate the output arrays; the extension
fills them and returns lengths/status information. Ordinary Python objects
can represent the much smaller index metadata.

Cython is also a reasonable **wrapper** around a concrete C++ entry point if it makes
buffer/error glue easier to maintain. For releases, include the generated
wrapper `.cpp` and portable core sources/headers in the source distribution.
Configure the normal release build to compile those C++ files; Cython regeneration is a
maintainer/development task. Setuptools can build this extension without
bringing the full native CMake project into Tolteca. See
[Cython compilation](https://cython.readthedocs.io/en/stable/src/userguide/source_files_and_compilation.html)
and [setuptools extensions](https://setuptools.pypa.io/en/latest/userguide/ext_modules.html).

Writing the **entire shared algorithm** in Cython is a different proposition.
Its ordinary generated modules have Python initialization/runtime machinery;
`nogil` does not make them standalone libraries. Do not link such generated
code into the acquisition executable and assume it needs no Python runtime.
Keep algorithms in ordinary standalone C++ and use Cython only for Python
glue. A C++ compiler is required even when the core includes no Eigen headers.
See [Cython's external C interface](https://docs.cython.org/en/latest/src/userguide/external_C_code.html).

## A Python-authored alternative

Pythran is a real candidate if authoring the shared rules in ordinary Python
becomes a priority. Its documented `-e` mode emits raw templated C++ without
Python glue, while the original module remains usable in Python. Generated
functions could sit behind the same native buffer adapter. This is closer
to the earlier suggestion of compiling one Python-authored algorithm for two
hosts than simply embedding a Cython module. See the
[Pythran CLI example](https://pythran.readthedocs.io/en/latest/CLI.html).

However, that native route adds Pythran support headers and its generated C++
interface needs a pinned generator version. Prefer the small handwritten
standard-C++ template approach for now. This is a design judgment, not a
Pythran performance comparison; no Pythran prototype has been implemented.

## Single source and acceptance gates

Maintain the C++ sources/headers in one canonical location. Include an automatically
exported, versioned copy in the Python source release if the repositories are
released separately; users must not need a Git submodule fetch, sibling
checkout, or preinstalled Kidscpp. CI checks the exported source against the
declared core revision. Generated or packaged copies are not independently
edited algorithm implementations.

Before adopting the boundary, build the same core in a native test executable
and in an installed Python extension. Exercise both standard-only and Eigen
instantiations of the shared numerical algorithm. Run independent
expected index/reduction fixtures through both, including the real sweep corpus.
Test chunk seams, partial dwells, channel reordering, invalid LO, masks and
borrowed-array lifetimes. Confirm the native executable does not link/import
Python. Run a source-only install of the portable distribution in a clean build
environment with the declared C++/Python prerequisites and no Spack, Eigen,
Tula, CMake, or Cython installation required by that release build. If a later
Python build includes Eigen acceleration, separately test its declared compiler
and bundled headers, still without a preinstalled full Kidscpp stack.

This gate isolates our new core's build burden. Tolteca's existing scientific
dependencies still need compatible installations of their own; making our
extension simple does not guarantee that SciPy, netCDF4, or PyArrow can all
be built from source without their respective toolchains.
