#!/usr/bin/env python3
"""Build this isolated experiment against installed Eigen and NetCDF-C."""
import json
import os
from pathlib import Path
import shlex
import subprocess

HERE = Path(__file__).resolve().parent
BUILD = HERE / "build"
BUILD.mkdir(exist_ok=True)

def pkg(*args):
    return subprocess.check_output(["pkg-config", *args], text=True).strip()

compiler = shlex.split(os.environ.get("CXX", "c++"))
command = [*compiler, "-std=c++23", "-O3", "-DNDEBUG", "-DEIGEN_DONT_PARALLELIZE",
           "-ffp-contract=off", "-Wall", "-Wextra", *shlex.split(pkg("--cflags", "eigen3", "netcdf")),
           str(HERE / "native.cpp"), *shlex.split(pkg("--libs", "netcdf")), "-o", str(BUILD / "native")]
subprocess.run(command, check=True)
meta = {"command": command, "eigen": pkg("--modversion", "eigen3"),
        "netcdf": pkg("--modversion", "netcdf"),
        "compiler": subprocess.check_output([*compiler, "--version"], text=True)}
(BUILD / "build.json").write_text(json.dumps(meta, indent=2) + "\n")
print(json.dumps(meta, indent=2))
