# Eigen-free algorithm, scalar and Eigen instantiations

Architecture proof, October 5, 2026. This is not a production reducer or a
performance benchmark.

Retained as an experiment, not the selected architecture. The current design
uses [independent NumPy and Eigen implementations with conformance tests](../../cross-language-conformance.md).

`core.hpp` contains a single two-pass population mean/stddev algorithm using
standard C++17 and elementwise arithmetic. It includes no Eigen header and
names no Eigen type. `portable.cpp` instantiates it with `double`, reading
int32 buffers one channel at a time. `eigen.cpp` instantiates the unchanged
template with Eigen row arrays, reading/promoting an entire channel row per
sample. Outputs are caller-owned, pre-sized and nonaliasing.

The Eigen adapter uses array semantics: `delta * delta` is elementwise,
not matrix multiplication. Unqualified `sqrt` with a `std::sqrt` fallback
selects the appropriate scalar or array operation through ADL. The core
retains sampled views and consumes expressions while their operands are alive;
it does not return a lazy expression referring to local temporaries.

Both executables check independently calculated results for three channels,
two spans of different lengths, signed samples, and a nonzero absolute start.
The scalar executable also checks empty-span rejection. No production block
detection, masking, model fitting, Python binding, or source distribution is
implemented here.

Validated locally with Apple Clang 21.0.0 and Eigen 5.0.1. Both built with
`-std=c++17 -O1 -Wall -Wextra -Wpedantic -Werror`, AddressSanitizer and
UndefinedBehaviorSanitizer, and ran with stack-use-after-return detection.
The portable compiler invocation had no Eigen include path; its dependency
file contained no Eigen headers. Both independent result checks passed and
the sanitizers reported no failures.

From this directory, reproduce using an installed Clang and, for the second
executable only, Eigen advertised through pkg-config:

```sh
build=$(mktemp -d)
clang++ -std=c++17 -O1 -g -Wall -Wextra -Wpedantic -Werror \
  -fsanitize=address,undefined -fno-omit-frame-pointer \
  portable.cpp -o "$build/portable"
ASAN_OPTIONS=detect_stack_use_after_return=1 "$build/portable"
clang++ -std=c++17 -O1 -g -Wall -Wextra -Wpedantic -Werror \
  -fsanitize=address,undefined -fno-omit-frame-pointer \
  $(pkg-config --cflags eigen3) eigen.cpp -o "$build/eigen"
ASAN_OPTIONS=detect_stack_use_after_return=1 "$build/eigen"
```

Sharing template source does not guarantee equal speed or bitwise results
under every compiler/optimization policy. Compare real-data performance,
layouts, allocations and numerical tolerances before selecting production
instantiations. In particular, the scalar proof's outer channel traversal is
not claimed to be the best portable implementation for row-major input.
