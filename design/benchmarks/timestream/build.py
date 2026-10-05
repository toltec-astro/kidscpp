#!/usr/bin/env python3
"""Build just this experiment, using the active pkg-config Eigen/NetCDF stack."""
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys

HERE = Path(__file__).resolve().parent
BUILD = HERE / "build"
BUILD.mkdir(exist_ok=True)

def pkg(*args):
    return subprocess.check_output(["pkg-config", *args], text=True).strip()

compiler = shlex.split(os.environ.get("CXX", "c++"))
flags = ["-std=c++23", "-O3", "-DNDEBUG", "-DEIGEN_DONT_PARALLELIZE",
         "-ffp-contract=off", "-fPIC", "-Wall", "-Wextra"]
kernel = BUILD / "kernel.o"
library = BUILD / ("libeigen_bench.dylib" if sys.platform == "darwin" else "libeigen_bench.so")
commands = [
    [*compiler, *flags, *shlex.split(pkg("--cflags", "eigen3")), "-c",
     str(HERE / "kernel.cpp"), "-o", str(kernel)],
    [*compiler, "-dynamiclib" if sys.platform == "darwin" else "-shared",
     str(kernel), "-o", str(library)],
    [*compiler, *flags, *shlex.split(pkg("--cflags", "netcdf")),
     str(HERE / "standalone.cpp"), str(kernel),
     *shlex.split(pkg("--libs", "netcdf")), "-o", str(BUILD / "eigen_bench")],
]
for command in commands:
    subprocess.run(command, check=True)
metadata = {"commands": commands, "eigen_pkg_version": pkg("--modversion", "eigen3"),
            "netcdf_pkg_version": pkg("--modversion", "netcdf"),
            "compiler": subprocess.check_output([*compiler, "--version"], text=True)}
(BUILD / "build.json").write_text(json.dumps(metadata, indent=2) + "\n")
print(json.dumps(metadata, indent=2))
