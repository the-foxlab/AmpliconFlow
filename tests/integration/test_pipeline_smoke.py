"""End-to-end Snakemake integration smoke test on the scrubbed HSV-1 fixture."""

from __future__ import annotations

import csv
import json
import os
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

import pytest
from Bio import SeqIO

pytestmark = pytest.mark.integration

REPO_ROOT = Path(__file__).resolve().parents[2]
SNAKEFILE_PATH = REPO_ROOT / "workflow" / "Snakefile"
VIRAL_FIXTURE_DIR = REPO_ROOT / "tests" / "fixtures" / "viral"
EXPECTED_CONTIGS = ("HSV_1_UL23", "HSV_1_UL30")
EXPECTED_TSV_HEADER = ["CHROM", "POS", "REF", "ALT", "FILTER", "DP", "AF"]
SAMPLES = ("sample_trimmed", "sample_untrimmed")


@dataclass(frozen=True)
class PipelineRunResult:
    """Paths and tools from a completed end-to-end integration run."""

    results_dir: Path
    reference_lengths: dict[str, int]
    samtools_bin: Path


def _find_snakemake_conda_env(conda_prefix: Path, env_yaml: Path) -> Path | None:
    """Locate an already-built Snakemake conda env in conda_prefix matching env_yaml."""
    if not conda_prefix.is_dir():
        return None
    target_yaml = env_yaml.read_text(encoding="utf-8").strip()
    for candidate_yaml in sorted(conda_prefix.glob("*.yaml")):
        if candidate_yaml.read_text(encoding="utf-8").strip() != target_yaml:
            continue
        env_dir = candidate_yaml.with_suffix("")
        setup_marker = candidate_yaml.with_suffix(".env_setup_done")
        if env_dir.is_dir() and setup_marker.is_file():
            return env_dir
    return None


def _run_checked(cmd: list[str], cwd: Path, label: str) -> subprocess.CompletedProcess[str]:
    """Execute a subprocess and fail with captured stdout/stderr on non-zero exit."""
    proc = subprocess.run(cmd, cwd=cwd, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        pytest.fail(
            f"{label} failed (exit {proc.returncode}).\n"
            f"Command: {' '.join(cmd)}\n"
            f"STDOUT:\n{proc.stdout}\n"
            f"STDERR:\n{proc.stderr}"
        )
    return proc


def _write_smoke_sample_sheet(sheet_path: Path, respro_db: Path) -> None:
    """Write the 2-sample HSV-1 smoke sheet (trimmed+respro and untrimmed without respro)."""
    fasta = VIRAL_FIXTURE_DIR / "HSV_1_UL23_UL30.fasta"
    bed = VIRAL_FIXTURE_DIR / "HSV_1_UL23_UL30.bed"
    r1 = VIRAL_FIXTURE_DIR / "hsv1_test_R1.fastq.gz"
    r2 = VIRAL_FIXTURE_DIR / "hsv1_test_R2.fastq.gz"

    sheet_path.write_text(
        "sample,reference_fasta,respro_db,bed,r1,r2\n"
        f"sample_trimmed,{fasta},{respro_db},{bed},{r1},{r2}\n"
        f"sample_untrimmed,{fasta},,,{r1},{r2}\n",
        encoding="utf-8",
    )


def _prepare_respro_db(
    work_dir: Path,
    snakemake_bin: str,
    conda_prefix: Path,
    respro_db_option: Path | None,
) -> Path:
    """Return user-supplied ResPro DB or build HerpesDRG on the fly inside the respro conda env."""
    if respro_db_option is not None:
        return respro_db_option

    respro_env_yaml = REPO_ROOT / "workflow" / "envs" / "respro.yaml"
    respro_env = _find_snakemake_conda_env(conda_prefix, respro_env_yaml)

    if respro_env is None:
        # Let Snakemake create all workflow conda environments under conda_prefix once.
        placeholder_db = work_dir / "placeholder.db"
        placeholder_db.write_bytes(b"")
        bootstrap_sheet = work_dir / "bootstrap_samples.csv"
        _write_smoke_sample_sheet(bootstrap_sheet, placeholder_db)
        _run_checked(
            [
                snakemake_bin,
                "--snakefile",
                str(SNAKEFILE_PATH),
                "--use-conda",
                "--conda-prefix",
                str(conda_prefix),
                "--conda-create-envs-only",
                "--cores",
                "1",
                "--config",
                f"sample_sheet={bootstrap_sheet}",
                f"results_dir={work_dir / 'bootstrap_results'}",
            ],
            cwd=REPO_ROOT,
            label="Snakemake conda environment creation",
        )
        respro_env = _find_snakemake_conda_env(conda_prefix, respro_env_yaml)
        assert respro_env is not None, (
            f"Could not find respro conda env in {conda_prefix} after --conda-create-envs-only"
        )

    respro_bin = respro_env / "bin" / "respro"
    assert respro_bin.is_file(), f"Missing respro binary in {respro_env}"

    db_path = work_dir / "herpesdrg.db"
    _run_checked(
        [
            str(respro_bin),
            "databases",
            "--download",
            "herpesdrg",
            "--no-additional-info",
            "-o",
            str(db_path),
        ],
        cwd=work_dir,
        label="ResPro HerpesDRG database download",
    )
    assert db_path.is_file() and db_path.stat().st_size > 0
    return db_path


def _parse_vcf(vcf_path: Path) -> tuple[list[str], str, list[dict[str, str]]]:
    """Parse VCF header lines, column header line, and variant record dictionaries."""
    meta_lines: list[str] = []
    col_header = ""
    records: list[dict[str, str]] = []
    with vcf_path.open(encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if not line:
                continue
            if line.startswith("##"):
                meta_lines.append(line)
            elif line.startswith("#CHROM"):
                col_header = line
            else:
                fields = line.split("\t")
                assert len(fields) >= 8, f"Malformed VCF row in {vcf_path}: {line!r}"
                records.append(
                    {
                        "CHROM": fields[0],
                        "POS": fields[1],
                        "ID": fields[2],
                        "REF": fields[3],
                        "ALT": fields[4],
                        "QUAL": fields[5],
                        "FILTER": fields[6],
                        "INFO": fields[7],
                    }
                )
    return meta_lines, col_header, records


def _parse_info_map(info_field: str) -> dict[str, str]:
    """Parse key=value pairs from a VCF INFO column."""
    parsed: dict[str, str] = {}
    for token in info_field.split(";"):
        if "=" in token:
            key, value = token.split("=", 1)
            parsed[key] = value
    return parsed


@pytest.fixture(scope="module")
def pipeline_run(
    request: pytest.FixtureRequest,
    tmp_path_factory: pytest.TempPathFactory,
) -> PipelineRunResult:
    """Execute the complete AmpliconFlow pipeline once on the scrubbed HSV-1 fixture."""
    snakemake_bin = shutil.which("snakemake")
    if snakemake_bin is None:
        pytest.fail("snakemake executable not found on PATH; activate workflow/envs/base.yaml")

    conda_prefix = Path(request.config.getoption("--conda-prefix")).expanduser().resolve()
    raw_respro_db = request.config.getoption("--respro-db")
    respro_db_option: Path | None = None
    if raw_respro_db is not None:
        respro_db_option = Path(raw_respro_db).expanduser().resolve()
        if not respro_db_option.is_file():
            raise pytest.UsageError(f"--respro-db path does not exist: {respro_db_option}")

    work_dir = tmp_path_factory.mktemp("ampliconflow_smoke")
    results_dir = work_dir / "results"
    conda_prefix.mkdir(parents=True, exist_ok=True)

    respro_db = _prepare_respro_db(
        work_dir=work_dir,
        snakemake_bin=snakemake_bin,
        conda_prefix=conda_prefix,
        respro_db_option=respro_db_option,
    )

    sample_sheet = work_dir / "smoke_samples.csv"
    _write_smoke_sample_sheet(sample_sheet, respro_db)

    cores = str(min(os.cpu_count() or 2, 4))
    _run_checked(
        [
            snakemake_bin,
            "--snakefile",
            str(SNAKEFILE_PATH),
            "--use-conda",
            "--conda-prefix",
            str(conda_prefix),
            "--cores",
            cores,
            "--config",
            f"sample_sheet={sample_sheet}",
            f"results_dir={results_dir}",
        ],
        cwd=REPO_ROOT,
        label="Snakemake end-to-end pipeline run",
    )

    aln_env = _find_snakemake_conda_env(conda_prefix, REPO_ROOT / "workflow" / "envs" / "aln.yaml")
    assert aln_env is not None, f"Could not find aln conda env in {conda_prefix}"
    samtools_bin = aln_env / "bin" / "samtools"
    assert samtools_bin.is_file(), f"Missing samtools binary in {aln_env}"

    ref_fasta = VIRAL_FIXTURE_DIR / "HSV_1_UL23_UL30.fasta"
    reference_lengths = {rec.id: len(rec.seq) for rec in SeqIO.parse(str(ref_fasta), "fasta")}
    assert set(reference_lengths.keys()) == set(EXPECTED_CONTIGS)

    return PipelineRunResult(
        results_dir=results_dir,
        reference_lengths=reference_lengths,
        samtools_bin=samtools_bin,
    )


class TestEndToEndViralPipeline:
    """Validate semantic correctness of every output stage from the HSV-1 smoke run."""

    @pytest.mark.parametrize("sample", SAMPLES)
    def test_indexed_bam_has_mapped_reads_on_both_hsv1_contigs(
        self,
        pipeline_run: PipelineRunResult,
        sample: str,
    ) -> None:
        bam = pipeline_run.results_dir / sample / f"{sample}.bam"
        bai = pipeline_run.results_dir / sample / f"{sample}.bam.bai"
        assert bam.is_file() and bam.stat().st_size > 0
        assert bai.is_file() and bai.stat().st_size > 0

        proc = _run_checked(
            [str(pipeline_run.samtools_bin), "idxstats", str(bam)],
            cwd=pipeline_run.results_dir,
            label=f"samtools idxstats {sample}",
        )
        mapped_by_contig: dict[str, int] = {}
        unmapped_total = 0
        for line in proc.stdout.splitlines():
            contig, _length, mapped, unmapped = line.split("\t")
            unmapped_total += int(unmapped)
            if contig != "*":
                mapped_by_contig[contig] = int(mapped)

        assert set(mapped_by_contig.keys()) == set(EXPECTED_CONTIGS)
        assert mapped_by_contig["HSV_1_UL23"] > 1000
        assert mapped_by_contig["HSV_1_UL30"] > 1000
        assert unmapped_total == 0

    @pytest.mark.parametrize("sample", SAMPLES)
    def test_consensus_fasta_has_expected_contigs_lengths_and_high_recovery(
        self,
        pipeline_run: PipelineRunResult,
        sample: str,
    ) -> None:
        consensus_path = pipeline_run.results_dir / sample / f"{sample}.consensus.fasta"
        assert consensus_path.is_file() and consensus_path.stat().st_size > 0

        records = list(SeqIO.parse(str(consensus_path), "fasta"))
        assert len(records) == len(EXPECTED_CONTIGS)

        matched_contigs: dict[str, str] = {}
        for rec in records:
            for contig in EXPECTED_CONTIGS:
                if contig in rec.id:
                    matched_contigs[contig] = str(rec.seq).upper()

        assert set(matched_contigs.keys()) == set(EXPECTED_CONTIGS)

        # Tolerance: allow small consensus length delta (<=20 bp) for genuine viral indels.
        for contig, seq in matched_contigs.items():
            ref_len = pipeline_run.reference_lengths[contig]
            assert abs(len(seq) - ref_len) <= 20, (
                f"{sample} {contig}: consensus len {len(seq)} vs ref len {ref_len}"
            )
            non_n_fraction = sum(base != "N" for base in seq) / len(seq)
            min_expected = 0.90 if contig == "HSV_1_UL23" else 0.75
            assert non_n_fraction >= min_expected, (
                f"{sample} {contig}: non-N fraction {non_n_fraction:.3f} < {min_expected}"
            )

    @pytest.mark.parametrize("sample", SAMPLES)
    def test_merged_vcf_has_valid_headers_snps_and_indels_meeting_thresholds(
        self,
        pipeline_run: PipelineRunResult,
        sample: str,
    ) -> None:
        vcf_path = pipeline_run.results_dir / sample / f"{sample}.vcf"
        assert vcf_path.is_file() and vcf_path.stat().st_size > 0

        meta_lines, col_header, records = _parse_vcf(vcf_path)
        assert any(line.startswith("##fileformat=VCFv4.2") for line in meta_lines)
        assert col_header.startswith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO")
        assert len(records) > 0

        contigs_seen = {rec["CHROM"] for rec in records}
        assert contigs_seen == set(EXPECTED_CONTIGS)

        snps = [rec for rec in records if len(rec["REF"]) == 1 and len(rec["ALT"]) == 1]
        indels = [rec for rec in records if len(rec["REF"]) != len(rec["ALT"])]
        assert len(snps) >= 5, f"Expected >=5 SNPs in {sample}, got {len(snps)}"
        assert len(indels) >= 1, f"Expected >=1 indel in {sample}, got {len(indels)}"

        # All PASS variants must satisfy configured variant_filter_min_depth=20 and min_af=0.1.
        pass_records = [rec for rec in records if rec["FILTER"] == "PASS"]
        assert len(pass_records) > 0
        for rec in pass_records:
            info = _parse_info_map(rec["INFO"])
            assert int(info["DP"]) >= 20
            assert float(info["AF"]) >= 0.1

    @pytest.mark.parametrize("sample", SAMPLES)
    def test_variants_tsv_has_expected_columns_and_matches_vcf_count(
        self,
        pipeline_run: PipelineRunResult,
        sample: str,
    ) -> None:
        vcf_path = pipeline_run.results_dir / sample / f"{sample}.vcf"
        tsv_path = pipeline_run.results_dir / sample / f"{sample}_variants.tsv"
        assert tsv_path.is_file() and tsv_path.stat().st_size > 0

        _, _, vcf_records = _parse_vcf(vcf_path)
        with tsv_path.open(encoding="utf-8", newline="") as handle:
            rows = list(csv.reader(handle, delimiter="\t"))

        assert rows[0] == EXPECTED_TSV_HEADER
        data_rows = rows[1:]
        assert len(data_rows) == len(vcf_records)
        assert len(data_rows) > 0
        assert {row[0] for row in data_rows} == set(EXPECTED_CONTIGS)

    def test_respro_outputs_exist_for_trimmed_sample_and_are_absent_for_untrimmed(
        self,
        pipeline_run: PipelineRunResult,
    ) -> None:
        trimmed_dir = pipeline_run.results_dir / "sample_trimmed"
        respro_html = trimmed_dir / "sample_trimmed.respro.html"
        respro_json = trimmed_dir / "sample_trimmed.respro.results.json"
        respro_tsv = trimmed_dir / "sample_trimmed.respro.results.tsv"
        respro_pdf = trimmed_dir / "sample_trimmed.respro.report.pdf"

        assert respro_html.is_file() and respro_html.stat().st_size > 0
        assert respro_json.is_file() and respro_json.stat().st_size > 0
        assert respro_tsv.is_file() and respro_tsv.stat().st_size > 0
        assert respro_pdf.is_file() and respro_pdf.stat().st_size > 0
        assert respro_pdf.read_bytes().startswith(b"%PDF-")

        html_text = respro_html.read_text(encoding="utf-8")
        assert "sample_trimmed" in html_text
        assert "UL23" in html_text
        assert "UL30" in html_text

        parsed_json = json.loads(respro_json.read_text(encoding="utf-8"))
        assert parsed_json

        untrimmed_dir = pipeline_run.results_dir / "sample_untrimmed"
        assert list(untrimmed_dir.glob("*.respro*")) == []

    def test_bamdash_plots_fastp_reports_and_run_summary_html_are_complete(
        self,
        pipeline_run: PipelineRunResult,
    ) -> None:
        for sample in SAMPLES:
            plot_html = pipeline_run.results_dir / sample / f"{sample}_plot.html"
            fastp_html = pipeline_run.results_dir / sample / f"{sample}.fastp.html"
            assert plot_html.is_file() and plot_html.stat().st_size > 0
            assert "<html" in plot_html.read_text(encoding="utf-8").lower()
            assert fastp_html.is_file() and fastp_html.stat().st_size > 0

        summary_path = pipeline_run.results_dir / "report_summary.html"
        assert summary_path.is_file() and summary_path.stat().st_size > 0
        summary_html = summary_path.read_text(encoding="utf-8")
        assert "sample_trimmed" in summary_html
        assert "sample_untrimmed" in summary_html
        assert "HSV_1_UL23" in summary_html
        assert "HSV_1_UL30" in summary_html
        assert "sample_trimmed/sample_trimmed.respro.html" in summary_html
        assert "Amplicon" in summary_html or "amplicon" in summary_html
        assert "Variant" in summary_html or "variant" in summary_html
