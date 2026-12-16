"""Snakemake workflow lint, schema enforcement, DAG branch, fan-out, and override tests."""

from __future__ import annotations

import re
import shlex
import shutil
import subprocess
from pathlib import Path

import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
SNAKEFILE_PATH = REPO_ROOT / "workflow" / "Snakefile"
SNAKEMAKE_BIN = shutil.which("snakemake")

pytestmark = pytest.mark.skipif(
    SNAKEMAKE_BIN is None,
    reason="snakemake executable not found on PATH",
)

PER_REFERENCE_RULES = (
    "split_bam_by_reference",
    "create_consensus",
    "call_variants_ivar",
    "transform_ivar_to_vcf",
    "filter_variants_lofreq",
    "bcftools_normalize_variants",
)

PER_SAMPLE_CORE_RULES = (
    "qc_trim",
    "map_reads",
    "merge_aln_and_cons_together",
    "merge_vcfs_together",
    "snpsift_extract_fields",
    "visualize_bam_bamdash",
)

_JOB_ROW_RE = re.compile(r"^([A-Za-z0-9_]+)\s+(\d+)\s*$")


def _run_snakemake(args: list[str]) -> subprocess.CompletedProcess[str]:
    assert SNAKEMAKE_BIN is not None
    cmd = [SNAKEMAKE_BIN, "--snakefile", str(SNAKEFILE_PATH), *args]
    return subprocess.run(cmd, cwd=REPO_ROOT, capture_output=True, text=True, check=False)


def _parse_job_stats(output: str) -> dict[str, int]:
    counts: dict[str, int] = {}
    in_table = False
    for line in output.splitlines():
        stripped = line.strip()
        if stripped == "Job stats:":
            in_table = True
            counts = {}
            continue
        if not in_table or stripped.startswith(("job", "---")):
            continue
        if not stripped:
            if counts:
                break
            continue
        match = _JOB_ROW_RE.match(stripped)
        if match and match.group(1) != "total":
            counts[match.group(1)] = int(match.group(2))
    return counts


def _extract_map_reads_filter_flags(output: str) -> tuple[str, str, str]:
    """Parse (-f value, -F value, -q value) from map_reads' rendered samtools view -b command."""
    matches: list[list[str]] = []
    for line in output.splitlines():
        stripped = line.strip()
        if stripped.startswith("samtools view -b ") and " -F " in stripped:
            matches.append(shlex.split(stripped))
    assert len(matches) == 1, f"Expected 1 map_reads samtools view line, found {len(matches)}:\n{output}"
    tokens = matches[0]
    return (
        tokens[tokens.index("-f") + 1],
        tokens[tokens.index("-F") + 1],
        tokens[tokens.index("-q") + 1],
    )


def _dry_run_job_stats(sheet: Path, results_dir: Path) -> dict[str, int]:
    result = _run_snakemake(
        [
            "--dry-run",
            "--quiet",
            "rules",
            "--config",
            f"sample_sheet={sheet}",
            f"results_dir={results_dir}",
        ]
    )
    assert result.returncode == 0, f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
    counts = _parse_job_stats(result.stdout + "\n" + result.stderr)
    assert counts, f"Could not parse Job stats:\n{result.stdout}\n{result.stderr}"
    return counts


@pytest.fixture
def make_sheet(tmp_path: Path):
    """Create tiny synthetic 3-contig FASTA, 2-contig BED, FASTQs, ResPro DB, and sample sheet."""
    fasta = tmp_path / "reference.fasta"
    fasta.write_text(
        ">ref_a\nACGTACGTACGTACGT\n"
        ">ref_b\nTGCATGCATGCATGCA\n"
        ">ref_c\nGGCCGGCCGGCCGGCC\n",
        encoding="utf-8",
    )
    bed = tmp_path / "primers_ab.bed"
    bed.write_text(
        "ref_a\t0\t4\tp1_LEFT\t1\t+\n"
        "ref_a\t12\t16\tp1_RIGHT\t1\t-\n"
        "ref_b\t0\t4\tp2_LEFT\t1\t+\n"
        "ref_b\t12\t16\tp2_RIGHT\t1\t-\n",
        encoding="utf-8",
    )
    r1 = tmp_path / "reads_R1.fastq.gz"
    r2 = tmp_path / "reads_R2.fastq.gz"
    respro_db = tmp_path / "dummy.db"
    for empty_file in (r1, r2, respro_db):
        empty_file.write_bytes(b"")

    def _build(rows: list[tuple[str, bool, bool]]) -> tuple[Path, Path]:
        """Build CSV from (sample_name, with_bed, with_respro) tuples; return (sheet, results_dir)."""
        lines = ["sample,reference_fasta,respro_db,bed,r1,r2"]
        for name, with_bed, with_respro in rows:
            lines.append(
                f"{name},{fasta},{respro_db if with_respro else ''},{bed if with_bed else ''},{r1},{r2}"
            )
        sheet = tmp_path / "samples.csv"
        sheet.write_text("\n".join(lines) + "\n", encoding="utf-8")
        return sheet, tmp_path / "out"

    return _build


def test_snakemake_lint_passes(make_sheet) -> None:
    sheet, out = make_sheet([("s_trimmed", True, True), ("s_untrimmed", False, False)])

    result = _run_snakemake(["--lint", "--config", f"sample_sheet={sheet}", f"results_dir={out}"])

    assert result.returncode == 0, f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"


def test_unknown_config_key_fails_schema_validation(make_sheet) -> None:
    sheet, out = make_sheet([("s_untrimmed", False, False)])

    result = _run_snakemake(
        [
            "--dry-run",
            "--config",
            f"sample_sheet={sheet}",
            f"results_dir={out}",
            "unknown_config_key=123",
        ]
    )

    assert result.returncode != 0
    assert "Error validating config file" in (result.stdout + result.stderr)


def test_trimmed_sample_schedules_masking_trimming_and_bed_subset_fan_out(make_sheet) -> None:
    # FASTA defines 3 contigs; BED targets only 2 (ref_a, ref_b).
    sheet, out = make_sheet([("s_trim", True, False)])

    counts = _dry_run_job_stats(sheet, out)

    assert counts.get("mask_reference") == 1
    assert counts.get("prepare_reference") == 1
    assert counts.get("trim_bam") == 2
    assert counts.get("primers_to_amplicons") == 1
    assert counts.get("create_run_report") == 1
    assert "copy_reference" not in counts
    assert "profile_with_respro" not in counts
    for rule in PER_REFERENCE_RULES:
        assert counts.get(rule) == 2
    for rule in PER_SAMPLE_CORE_RULES:
        assert counts.get(rule) == 1


def test_untrimmed_sample_schedules_copy_reference_and_full_contig_fan_out(make_sheet) -> None:
    sheet, out = make_sheet([("s_wgs", False, False)])

    counts = _dry_run_job_stats(sheet, out)

    assert counts.get("copy_reference") == 1
    assert counts.get("prepare_reference") == 1
    assert counts.get("create_run_report") == 1
    assert "mask_reference" not in counts
    assert "trim_bam" not in counts
    assert "primers_to_amplicons" not in counts
    assert "profile_with_respro" not in counts
    for rule in PER_REFERENCE_RULES:
        assert counts.get(rule) == 3
    for rule in PER_SAMPLE_CORE_RULES:
        assert counts.get(rule) == 1


def test_mixed_sheet_schedules_both_branches_and_optional_respro(make_sheet) -> None:
    sheet, out = make_sheet([("s_trim", True, True), ("s_wgs", False, False)])

    counts = _dry_run_job_stats(sheet, out)

    assert counts.get("mask_reference") == 1
    assert counts.get("copy_reference") == 1
    assert counts.get("prepare_reference") == 2
    assert counts.get("trim_bam") == 2
    assert counts.get("primers_to_amplicons") == 1
    assert counts.get("profile_with_respro") == 1
    assert counts.get("create_run_report") == 1
    for rule in PER_REFERENCE_RULES:
        assert counts.get(rule) == 5
    for rule in PER_SAMPLE_CORE_RULES:
        assert counts.get(rule) == 2


def test_shared_reference_and_bed_across_two_samples_prepares_reference_once(make_sheet) -> None:
    sheet, out = make_sheet([("s1", True, False), ("s2", True, False)])

    counts = _dry_run_job_stats(sheet, out)

    assert counts.get("mask_reference") == 1
    assert counts.get("prepare_reference") == 1
    assert counts.get("trim_bam") == 4
    assert counts.get("create_run_report") == 1
    for rule in PER_REFERENCE_RULES:
        assert counts.get(rule) == 4
    for rule in PER_SAMPLE_CORE_RULES:
        assert counts.get(rule) == 2


def test_cli_config_overrides_propagate_into_rendered_rule_commands(make_sheet) -> None:
    sheet, out = make_sheet([("s_cfg", True, False)])

    result = _run_snakemake(
        [
            "--dry-run",
            "-p",
            "--config",
            f"sample_sheet={sheet}",
            f"results_dir={out}",
            "mapping_min_mapq=23",
            "bamdash_export_svg=False",
        ]
    )

    assert result.returncode == 0, f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
    combined = result.stdout + "\n" + result.stderr
    assert "-q 23" in combined
    assert "--no-svg" in combined


@pytest.mark.parametrize(
    ("config_overrides", "expected_required_flags", "expected_excluded_flags", "expected_min_mapq"),
    [
        ([], "3", "2308", "15"),
        (["mapping_excluded_sam_flags=4"], "3", "4", "15"),
        (["mapping_required_sam_flags=1", "mapping_excluded_sam_flags=260"], "1", "260", "15"),
        (["mapping_min_mapq=0"], "3", "2308", "0"),
        (["mapping_min_mapq=23"], "3", "2308", "23"),
    ],
    ids=[
        "defaults",
        "retain_secondary_and_supplementary",
        "custom_required_and_excluded_flags",
        "mapq_zero_for_duplicated_regions",
        "custom_mapq_23",
    ],
)
def test_map_reads_renders_expected_samtools_filter_flags(
    make_sheet,
    config_overrides: list[str],
    expected_required_flags: str,
    expected_excluded_flags: str,
    expected_min_mapq: str,
) -> None:
    sheet, out = make_sheet([("s_map", False, False)])

    result = _run_snakemake(
        [
            "--dry-run",
            "-p",
            "--config",
            f"sample_sheet={sheet}",
            f"results_dir={out}",
            *config_overrides,
        ]
    )

    assert result.returncode == 0, f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
    required_flags, excluded_flags, min_mapq = _extract_map_reads_filter_flags(
        result.stdout + "\n" + result.stderr
    )
    assert required_flags == expected_required_flags
    assert excluded_flags == expected_excluded_flags
    assert min_mapq == expected_min_mapq


@pytest.mark.parametrize(
    "invalid_override",
    [
        "mapping_min_mapq=-1",
        "bwa_min_alignment_score=-1",
        "mapping_excluded_sam_flags=4096",
    ],
    ids=["negative_mapq", "negative_bwa_score", "excluded_sam_flags_out_of_range"],
)
def test_invalid_mapping_config_fails_schema_validation(
    make_sheet,
    invalid_override: str,
) -> None:
    sheet, out = make_sheet([("s_invalid", False, False)])

    result = _run_snakemake(
        [
            "--dry-run",
            "--config",
            f"sample_sheet={sheet}",
            f"results_dir={out}",
            invalid_override,
        ]
    )

    assert result.returncode != 0
    assert "Error validating config file" in (result.stdout + result.stderr)
