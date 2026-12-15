"""Shared pytest configuration, CLI options, and repository path fixtures."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))


@pytest.fixture(scope="session")
def repo_root() -> Path:
    """Return the absolute path to the repository root."""
    return REPO_ROOT


@pytest.fixture(scope="session")
def viral_fixture_dir() -> Path:
    """Return the directory containing the scrubbed HSV-1 test fixture."""
    return REPO_ROOT / "tests" / "fixtures" / "viral"


@pytest.fixture(scope="session")
def conda_prefix(request: pytest.FixtureRequest) -> Path:
    """Return the resolved reusable conda prefix for Snakemake integration tests."""
    raw = request.config.getoption("--conda-prefix")
    return Path(raw).expanduser().resolve()


@pytest.fixture(scope="session")
def respro_db_option(request: pytest.FixtureRequest) -> Path | None:
    """Return the user-supplied ResPro DB path if provided, else None."""
    raw = request.config.getoption("--respro-db")
    if raw is None:
        return None
    db_path = Path(raw).expanduser().resolve()
    if not db_path.is_file():
        raise pytest.UsageError(f"--respro-db path does not exist: {db_path}")
    return db_path
