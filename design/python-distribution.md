# Native Python distribution options (research)

Current decision: Tolteca retains its own NumPy implementation, with no new
mandatory native extension or vendored Eigen. See the
[module and conformance design](cross-language-conformance.md). The proposal
and ABI research below apply only if an optional native binding is pursued;
the formerly recommended mandatory shared-core distribution is superseded.

Research checked October 5, 2026. The clarified requirement includes a simple
source build when a wheel is unavailable. The recommended minimum shared
component is a [standard-C++ core without Eigen](portable-preparation-core.md)
with a direct CPython extension or Cython-generated C++ wrapper. A suitable
C++ compiler and Python development headers are source-build prerequisites; Spack and
the full C++ scientific stack must not be required for this component.

Prebuilt wheels remain the convenient default. Modern C++/Eigen/GrPPI/model
components remain in the native application and can have additional Python
bindings, without becoming requirements of basic bookkeeping. Shared numerical
templates have a standard-only instantiation for Python and an Eigen adapter
in Kidscpp. A [compiled proof](prototypes/generic-reduction/README.md) establishes
this for two-pass means/stddev; production performance and independent source
installation still need validation. An optional Eigen-accelerated extension
with bundled headers remains available if measurements justify it.
The ABI/binding research below applies to those richer C++ extensions as
well. No installation policy or production dependency has yet been changed.

## The actual current coupling

[`kidscpp/CMakeLists.txt`](../CMakeLists.txt) currently finds the complete Tula
component set at configuration time and publicly links the single `kids`
target to ECSV, NetCDF, logging, enums, Eigen, and GrPPI. A binding added to
that target would inherit a larger dependency stack than indexing and
in-memory sweep reduction need.

[`tolteca/pyproject.toml`](../../../python/tolteca/pyproject.toml) already targets
CPython 3.13+ and depends on scientific packages with native components,
including NumPy consumers, SciPy, netCDF4, and PyArrow. Keeping Tolteca's own
package independently installable does not imply every dependency must be
implemented in Python or shipped as a platform-independent wheel.

## Recommended distribution boundary

Keep Tolteca as its own Python distribution. Publish a small separately
versioned native distribution, provisionally called `kidscpp-core`, and build
it from the same portable sources used by the native CLI. Users on supported
platforms install wheels; a source release includes the C++ sources/headers needed to
build locally without Spack, Tula, or native library search-path configuration.
Both installation paths need release tests; neither exists for this new
component today.

| Component | Python distribution role | Native standalone role |
| --- | --- | --- |
| Acquisition indexing, plans, frequency construction and identities | Standard C++ in the small core extension | Same implementation linked into CLI |
| Numerical sweep preparation | Standard-only instantiation of shared templates | Eigen instantiation through an adapter, preserving the shared algorithm |
| Eigen and critical model/scalar templates | Concrete bindings to shared C++ kernels where exposed; no templates cross into Python | Full scientific implementation and storage adapters |
| GrPPI execution abstraction | Outside the portable core; optional in richer C++ binding | Selected supported execution backends invoking the same C or C++ kernels |
| OpenMP/oneTBB or other execution runtimes | Bundle and validate when enabled; avoid making them mandatory for initial wheels | Available in controlled deployment builds |
| Ceres fitting | Native component can be bundled when Python fitting is exposed; explicit capability/dependency choice | Included in the acquisition fitting build |
| NetCDF/HDF5, YAML/ECSV and CLI machinery | Existing Python readers can feed arrays; native file APIs can be a later distribution component | Fully retained in the standalone tool |
| xarray/DataTree, Astropy table views and diagnostics | Python adapters over native arrays/index | Not a dependency of the standalone numerical core |

The initial small wheel need not export native file I/O. That keeps it from
requiring a second NetCDF/HDF5 stack inside a process already using netCDF4.
It does not prevent a full native file API later, provided library coexistence
is tested. Likewise, Ceres is not intrinsically incompatible with wheels;
shipping it increases dependency and platform work rather than forcing a
different implementation language.

Refactor component discovery so a core-only build does not configure or
install unused I/O/fitting backends. Make its source archive build without
sibling repositories or a preexisting Spack environment, using pinned build
inputs. A source build still needs a suitable compiler; prebuilt wheel
availability is what provides the compiler-free user experience.

## Binding and build choices in 2026

| Choice | Assessment for this project |
| --- | --- |
| Direct CPython extension or Cython C++ wrapper with setuptools | Preferred for the portable preparation core and lightweight source builds. Ship generated C++ if using Cython; no Eigen required for the default instantiation. |
| Small C++/Eigen extension with setuptools | Candidate for reusing numerical templates while keeping the source build independent of the full Kidscpp stack. Bundle headers; require and test a suitable C++ compiler. |
| nanobind with CMake and scikit-build-core | Suitable for optional richer C++ APIs; not a requirement of the minimum preparation component. Conventional stable-ABI builds remain a candidate. |
| nanobind 3 split mode | A relevant new option that reduces our wheel matrix using a separate version-specific runtime backend. Evaluate against the conventional build before adding that runtime dependency. |
| pybind11 | A valid established alternative with NumPy/buffer support; changing to it does not remove native packaging responsibilities. |
| Direct CPython C API | More manual work for ownership, errors and array handling. CPython is the interpreter/API, not a language shared with standalone C++. |
| Cython | A useful wrapper over the portable C++ core. A Cython-authored algorithm is not automatically a standalone library without Python initialization. |
| C ABI plus CFFI or ctypes | Appropriate if independently built native clients require a stable C interface. Requires explicit handles, error/status conventions and buffer lifetimes; still needs a distributable native library. |

Nanobind's [packaging guide](https://nanobind.readthedocs.io/en/latest/packaging.html)
uses scikit-build-core and cibuildwheel. Its normal stable-ABI mode supports
Python 3.12+; Tolteca's current Python 3.13 minimum already avoids the older
interpreter gap. Ordinary `abi3` reduces Python-version variants, not OS/CPU
variants or C++ runtime compatibility requirements. Validate the actual wheel
on each supported interpreter and platform.

[Nanobind 3.0](https://nanobind.readthedocs.io/en/latest/changelog.html)
introduced split mode in August 2026; its 3.1 release is dated September 28.
[Split mode](https://nanobind.readthedocs.io/en/latest/split_mode.html) separates
the extension frontend from a backend package built for individual Python
versions. It requires compatible platform toolchains and does not offer
official musllinux backend wheels. It is promising but adds a runtime
dependency. Our operations cross the binding once per batch, so dispatch
improvements alone do not justify adopting it without measurement.

Free-threaded Python needs a separate support/test track. CPython 3.13/3.14
free-threaded extensions require distinct builds; ordinary `abi3` is not a
universal free-threading solution. Nanobind documents provisional `abi3t`
support for split-mode Python 3.15+ separately. These features are not required
to release the GIL during a native kernel on conventional CPython, or to run
the established 13 independent acquisition processes. See
[CPython's extension guidance](https://docs.python.org/3.14/howto/free-threading-extensions.html).

The relevant alternative documentation is
[pybind11's NumPy interface](https://pybind11.readthedocs.io/en/stable/advanced/pycpp/numpy.html),
[Cython's C++ wrapping](https://docs.cython.org/en/latest/src/userguide/wrapping_CPlusPlus.html),
and [CFFI's overview](https://cffi.readthedocs.io/en/latest/overview.html).
None of these choices turns arbitrary compiled dependencies into pure Python.

## What must remain portable

The common boundary is arrays, scalar options, units, stable identities, and
owned results. Keep Eigen expressions, Ceres internals, GrPPI policy types,
and template inheritance behind the binding. Instantiate supported numerical
types in C++; Python calls concrete operations.

The minimum extension uses standard C++ without Eigen. It should
use the language baseline its implementation actually needs; it need not
inherit the full application's C++23 requirement. For additional full-engine
components, use C++23 features supported by their wheel toolchains and deployment targets.
Evaluate newer features individually. Build portable wheels for an explicit
CPU baseline instead of unconditionally using `-march=native`; measured
runtime dispatch can add optimized kernels. A separately tuned acquisition
build can use its known host configuration with the same scientific contract.

Modern compilation does not erase runtime compatibility limits. In particular,
[auditwheel](https://github.com/pypa/auditwheel) can bundle eligible shared
dependencies but cannot repair a binary requiring a too-new libc/libstdc++.
This is why CI must build against supported deployment baselines, inspect
linked symbols/libraries, and test installed artifacts on clean machines.
NetCDF/HDF5, Ceres and parallel runtimes need deliberate build and bundling
choices; requiring users to point at an HPC installation is not easy mode.

## Installation modes and release gate

The intended user experience is a normal `pip install tolteca` that resolves
a compatible core wheel or builds its extension from the source release.
The CLI remains a separate installation. The portable source path needs
normal C++/Python build prerequisites. An optional Eigen-accelerated Python
component would also include pinned Eigen headers, but not the full native
scientific stack. This promise
concerns our new core, not source builds of every existing Tolteca dependency.

If Tolteca must install without Kidscpp, make the core an optional dependency
and import it only when the relevant operation is requested. Reading existing
products and diagnostics can remain available. Preserving *all reduction*
without it additionally requires a clearly identified Python backend and
cross-backend semantic tests. That would deliberately revise the previous
single-production-implementation recommendation; installation alone and
identical functionality without native code are different promises.

Before making a native dependency mandatory, demonstrate:

1. The portable core builds from the release source archive using its declared
   C++/Python build tools, with no Eigen, Tula, CMake, Cython,
   sibling checkout or Spack prefix required by that release build.
   The proof uses C++17; validate the production minimum against the release
   platform matrix. If optional Eigen acceleration is selected, separately
   demonstrate its source build with bundled headers.
2. Binary-only installation in clean environments succeeds for each supported
   Python/OS/CPU target, with no compiler or system package manager.
3. Tests run against the installed wheel, covering axes/reduction, array
   ownership, strides/dtypes, version compatibility, and coexistence with
   the scientific Python stack. Native CLI and wheel use the same core revision.
4. Import cost, artifact size and numerical performance meet measured budgets;
   failure clearly identifies unsupported platforms or unavailable capabilities.

[cibuildwheel](https://cibuildwheel.pypa.io/en/stable/) provides cross-platform
wheel building/testing and repair integration. It moves this work into our
release process; it does not remove the need to maintain a supported matrix.
The first gate is a clean source build of the portable preparation extension.
For additional C++ bindings, compare conventional nanobind `abi3` with split
mode separately before choosing their release configuration.
