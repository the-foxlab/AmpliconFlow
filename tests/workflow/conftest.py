"""Shared helpers and synthetic dataset factories for Snakemake workflow tests."""

from __future__ import annotations

import re
import shutil
import subprocess
from pathlib import Path

import pytest

from tests.conftest import REPO_ROOT

SNAKEFILE_PATH = REPO_ROOT / "workflow" / "Snakefile"
SNAKEMAKE_BIN = shutil.which("snakemake")

requires_snakemake = pytest.mark.skipif(
    SNAKEMAKE_BIN is None,
    reason="snakemake executable not found on PATH",
)

_JOB_ROW_RE = re.compile(r"^([A-Za-z0-9_]+)\s+(\d+)\s*$")


def run_snakemake(args: list[str], cwd: Path = REPO_ROOT) -> subprocess.CompletedProcess[str]:
    """Execute Snakemake against workflow/Snakefile and return the completed process."""
    assert SNAKEMAKE_BIN is not None
    cmd = [SNAKEMAKE_BIN, "--snakefile", str(SNAKEFILE_PATH), *args]
    return subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, check=False)


def parse_job_stats(output: str) -> dict[str, int]:
    """Parse the Snakemake dry-run 'Job stats:' table into {rule_name: count}."""
    counts: dict[str, int] = {}
    in_table = False
    for line in output.splitlines():
        stripped = line.strip()
        if stripped == "Job stats:":
            in_table = True
            counts = {}
            continue
        if not in_table:
            continue
        if stripped.startswith(("job", "---")):
            continue
        if not stripped:
            if counts:
                break
            continue
        match = _JOB_ROW_RE.match(stripped)
        if match:
            rule_name, raw_count = match.group(1), int(match.group(2))
            if rule_name != "total":
                counts[rule_name] = raw_count
    return counts


@pytest.fixture
def make_synthetic_workflow_inputs(tmp_path: Path):
    """Create tiny synthetic FASTA/BED/FASTQ/ResPro files and sample-sheet writer in tmp_path."""

    def _factory(rows: list[dict[str, str]]) -> dict[str, Path]:
        fasta = tmp_path / "reference.fasta"
        fasta.write_text(
            ">ref_a\nACGTACGTACGTACGT\n"
            ">ref_b\nTGCATGCATGCATGCA\n"
            ">ref_c\nGGCCGGCCGGCCGGCC\n",
            encoding="utf-8",
        )

        bed_a = tmp_path / "primers_a.bed"
        bed_a.write_text(
            "ref_a\t0\t4\tp1_LEFT\t1\t+\n"
            "ref_a\t12\t16\tp1_RIGHT\t1\t-\n",
            encoding="utf-8",
        )

        bed_ab = tmp_path / "primers_ab.bed"
        bed_ab.write_text(
            "ref_a\t0\t4\tp1_LEFT\t1\t+\n"
            "ref_a\t12\t16\tp1_RIGHT\t1\t-\n"
            "ref_b\t0\t4\tp2_LEFT\t1\t+\n"
            "ref_b\t12\t16\tp2_RIGHT\t1\t-\n",
            encoding="utf-8",
        )

        r1 = tmp_path / "reads_R1.fastq.gz"
        r2 = tmp_path / "reads_R2.fastq.gz"
        respro_db = tmp_path / "herpesdrg_dummy.db"
        r1.write_bytes(b"")
        r2.write_bytes(b"")
        respro_db.write_bytes(b"")

        path_tokens = {
            "fasta": str(fasta),
            "bed_a": str(bed_a),
            "bed_ab": str(bed_ab),
            "r1": str(r1),
            "r2": str(r2),
            "respro_db": str(respro_db),
        }

        lines = ["sample,reference_fasta,respro_db,bed,r1,r2"]
        for row in rows:
            ref_val = path_tokens.get(row.get("reference_fasta", "fasta"), row.get("reference_fasta", ""))
            respro_val = path_tokens.get(row.get("respro_db", ""), row.get("respro_db", ""))
            bed_val = path_tokens.get(row.get("bed", ""), row.get("bed", ""))
            r1_val = path_tokens.get(row.get("r1", "r1"), row.get("r1", ""))
            r2_val = path_tokens.get(row.get("r2", "r2"), row.get("r2", ""))
            lines.append(f"{row['sample']},{ref_val},{respro_val},{bed_val},{r1_val},{r2_val}")

        sheet = tmp_path / "samples.csv"
        sheet.write_text("\n".join(lines) + "\n", encoding="utf-8")

        return {
            "sheet": sheet,
            "fasta": fasta,
            "bed_a": bed_a,
            "bed_ab": bed_ab,
            "r1": r1,
            "r2": r2,
            "respro_db": respro_db,
            "results_dir": tmp_path / "out",
        }

    return _factory
