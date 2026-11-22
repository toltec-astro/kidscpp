"""Spack package for TolTEC KIDs timestream processing."""

from spack.package import (
    depends_on,
    extends,
    on_package_attributes,
    run_after,
    variant,
    version,
    working_dir,
)
from spack.util.executable import Executable
from spack_repo.builtin.build_systems.cmake import CMakePackage


class Kidscpp(CMakePackage):
    """Build the Kidscpp library and its real timestream reader/solver tests."""

    homepage = "https://github.com/toltec-astro/kidscpp"
    git = "https://github.com/toltec-astro/kidscpp.git"

    version("3.1.0", commit="06b3130ba7f6f96b509011c5855f635f76a25087")

    variant(
        "openmp",
        default=True,
        description="Enable OpenMP in the transitive Tula performance layer",
    )
    variant("cli", default=True, description="Build the standalone Kidscpp command")
    variant("python", default=False, description="Install optional native Python interfaces")

    extends("python", when="+python", type=("build", "link", "run"))
    depends_on("python@3.10:", when="+python", type=("build", "link", "run"))
    depends_on("py-nanobind@2.12:", when="+python", type="build")
    depends_on("py-numpy@1.23:", when="+python", type=("build", "run"))
    depends_on("py-pytest", when="+python", type="test")
    depends_on("py-pyyaml", when="+python", type="test")

    depends_on("cmake@3.25:", type="build")
    depends_on("cxx", type="build")
    depends_on("tula-cmake@3.2:3", type="build")
    depends_on("eigen@3.4:3", type=("build", "link"))
    depends_on("netcdf-c", type=("build", "link"))
    depends_on("cli11@2.4:", when="+cli", type="build")
    depends_on(
        "tula@3.1:3+ecsv+netcdf+enum+grppi+fitting+openmp",
        when="+openmp",
        type=("build", "link"),
    )
    depends_on(
        "tula@3.1:3+ecsv+netcdf+enum+grppi+fitting~openmp",
        when="~openmp",
        type=("build", "link"),
    )
    depends_on("googletest@1.14:~shared", type=("build", "test"))

    def cmake_args(self) -> list[str]:
        """Enable native tests only when Spack requests package testing."""
        args = [
            self.define("KIDS_BUILD_TESTS", self.run_tests),
            self.define_from_variant("KIDS_BUILD_CLI", "cli"),
            self.define_from_variant("KIDS_BUILD_PYTHON", "python"),
            self.define("KIDSCPP_PACKAGE_SPEC", str(self.spec)),
            self.define("KIDSCPP_DAG_HASH", self.spec.dag_hash()),
        ]
        if "+python" in self.spec:
            args.extend([
                self.define("Python_EXECUTABLE", self.spec["python"].command.path),
                self.define("KIDS_PYTHON_INSTALL_DIR", self.spec["python"].package.platlib),
            ])
        return args

    @run_after("build")
    @on_package_attributes(run_tests=True)
    def check(self) -> None:
        """Run the Kidscpp behavior tests before installation."""
        with working_dir(self.build_directory):
            ctest = Executable("ctest")
            listing = ctest("-N", output=str)
            if "Total Tests: 0" in listing:
                raise RuntimeError("Kidscpp configured without tests")
            ctest("--output-on-failure")
