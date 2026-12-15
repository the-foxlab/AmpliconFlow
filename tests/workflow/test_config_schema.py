"""Minimal Snakemake workflow lint, dry-run, and config schema-wiring checks."""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
SNAKEFILE_PATH = REPO_ROOT / "workflow" / "Snakefile"

SNAKEMAKE_BIN = shutil.which("snakemake")
requires_snakemake = pytest.mark.skipif(
    SNAKEMAKE_BIN is None,
    reason="snakemake executable not found on PATH",
)


def _run_snakemake(args: list[str], cwd: Path = REPO_ROOT) -> subprocess.CompletedProcess[str]:
    """Execute Snakemake with the repository Snakefile and return the completed process."""

    assert SNAKEMAKE_BIN is not None
    cmd = [SNAKEMAKE_BIN, "--snakefile", str(SNAKEFILE_PATH), *args]
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, check=False)


@pytest.fixture
def make_workflow_sample_sheet(tmp_path: Path):
    """Create a synthetic multi-sample sheet (trimmed + untrimmed + respro) for Snakemake dry-runs."""

    def _factory() -> Path:
        fasta = tmp_path / "reference.fasta"
        fasta.write_text(">ref_a\nACGTACGTACGT\n>ref_b\nTGCATGCATGCA\n", encoding="utf-8")

        bed = tmp_path / "primers.bed"
        bed.write_text(
            "ref_a\t0\t4\tp1_LEFT\t1\t+\nref_a\t8\t12\tp1_RIGHT\t1\t-\n",
            encoding="utf-8",
        )

        r1 = tmp_path / "sample_R1.fastq.gz"
        r2 = tmp_path / "sample_R2.fastq.gz"
        respro_db = tmp_path / "test.db"
        r1.write_bytes(b"")
        r2.write_bytes(b"")
        respro_db.write_bytes(b"")

        sheet = tmp_path / "samples.csv"
        sheet.write_text(
            "sample,reference_fasta,respro_db,bed,r1,r2\n"
            f"s_trimmed,{fasta},{respro_db},{bed},{r1},{r2}\n"
            f"s_untrimmed,{fasta},,,{r1},{r2}\n",
            encoding="utf-8",
        )
        return sheet

    return _factory


@requires_snakemake
def test_snakemake_lint_passes(tmp_path: Path, make_workflow_sample_sheet) -> None:
    sheet = make_workflow_sample_sheet()
    result = _run_snakemake(
        ["--lint", "--config", f"sample_sheet={sheet}", f"results_dir={tmp_path / 'out'}"]
    )
    assert result.returncode == 0, f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"


@requires_snakemake
def test_snakemake_dry_run_passes_and_enforces_schema(
    tmp_path: Path,
    make_workflow_sample_sheet,
) -> None:
    sheet = make_workflow_sample_sheet()
    ok = _run_snakemake(
        [
            "--dry-run",
            "--config",
            f"sample_sheet={sheet}",
            f"results_dir={tmp_path / 'out'}",
        ]
    )
    assert ok.returncode == 0, f"stdout:\n{ok.stdout}\nstderr:\n{ok.stderr}"

    bad = _run_snakemake(
        [
            "--dry-run",
            "--config",
            f"sample_sheet={sheet}",
            f"results_dir={tmp_path / 'out'}",
            "unknown_config_key=123",
        ]
    )
    assert bad.returncode != 0
    assert "Error validating config file" in (bad.stdout + bad.stderr)
