"""Explicit installed-consumer gate: missing peers or fixtures are failures."""
from pathlib import Path

import kidscpp
import pytest


def pytest_addoption(parser):
    parser.addoption("--kidscpp-package-root", required=True, help="Installed site-packages directory")
    parser.addoption("--data-root", required=True, help="tolteca_test_data directory")
    parser.addoption("--kidscpp-cli", required=True, help="Installed kidscpp executable")


def pytest_sessionstart(session):
    root = Path(session.config.getoption("--kidscpp-package-root")).resolve()
    if not Path(kidscpp.__file__).resolve().is_relative_to(root):
        raise pytest.UsageError(f"Loaded {kidscpp.__file__}, expected Kidscpp under {root}")


@pytest.fixture(scope="session")
def data_root(request):
    root = Path(request.config.getoption("--data-root")) / "data_lmt/toltec/tcs/toltec0"
    if not root.is_dir():
        pytest.fail(f"Missing reference data: {root}")
    return root


@pytest.fixture(scope="session")
def tune_path(data_root):
    return data_root / "toltec0_131289_000_0001_2025_03_19_12_24_21_tune.nc"


@pytest.fixture(scope="session")
def stream_path(data_root):
    return data_root / "toltec0_131289_000_0002_2025_03_19_12_25_40.nc"


@pytest.fixture(scope="session")
def kidscpp_cli(request):
    path = Path(request.config.getoption("--kidscpp-cli")).resolve()
    if not path.is_file():
        pytest.fail(f"Missing installed CLI: {path}")
    return path
