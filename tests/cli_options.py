"""Pytest plugin registering CLI options early (loaded via pyproject.toml addopts)."""

from __future__ import annotations

from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parent.parent


def pytest_addoption(parser: pytest.Parser) -> None:
    """Register CLI options for Snakemake integration tests."""
    parser.addoption(
        "--conda-prefix",
        action="store",
        default=str(REPO_ROOT / ".snakemake" / "conda"),
        help=(
            "Reusable conda environment cache directory passed to Snakemake "
            "--conda-prefix during integration tests (default: <repo>/.snakemake/conda)."
        ),
    )
    parser.addoption(
        "--respro-db",
        action="store",
        default=None,
        help=(
            "Optional path to a local ResistanceProfiler (.db) database to reuse "
            "offline in integration tests instead of downloading HerpesDRG."
        ),
    )
