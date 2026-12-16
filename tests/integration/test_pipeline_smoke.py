"""End-to-end Snakemake integration tests on the scrubbed HSV-1 fixture."""

from __future__ import annotations

import csv
import json
import os
import re
import shutil
import subprocess
from dataclasses import dataclass
from pathlib import Path

import pytest
from Bio import SeqIO

from workflow.scripts.snakefile_helpers import build_ref_id

pytestmark = pytest.mark.integration

REPO_ROOT = Path(__file__).resolve().parents[2]
SNAKEFILE_PATH = REPO_ROOT / "workflow" / "Snakefile"
VIRAL_FIXTURE_DIR = Path(__file__).resolve().parent / "fixtures" / "viral"
EXPECTED_OUTPUT_DIR = VIRAL_FIXTURE_DIR / "expected"
FIXTURE_FASTA = VIRAL_FIXTURE_DIR / "HSV_1_UL23_UL30.fasta"
FIXTURE_BED = VIRAL_FIXTURE_DIR / "HSV_1_UL23_UL30.bed"
FIXTURE_R1 = VIRAL_FIXTURE_DIR / "hsv1_test_R1.fastq.gz"
FIXTURE_R2 = VIRAL_FIXTURE_DIR / "hsv1_test_R2.fastq.gz"

EXPECTED_CONTIGS = ("HSV_1_UL23", "HSV_1_UL30")
EXPECTED_TSV_HEADER = ["CHROM", "POS", "REF", "ALT", "FILTER", "DP", "AF"]
SAMPLES = ("sample_trimmed", "sample_untrimmed")
INDEX_SUFFIXES = (".fai", ".amb", ".ann", ".bwt", ".pac", ".sa")
CONSENSUS_MIN_DEPTH = 10
CONSENSUS_MIN_AF = 0.75
CIGAR_REF_RE = re.compile(r"(\d+)([MDN=X])")


@dataclass(frozen=True)
class PrimerInterval:
    """Single primer coordinate entry from the amplicon BED file."""

    contig: str
    start: int
    end: int
    name: str
    strand: str


@dataclass(frozen=True)
class PipelineRunResult:
    """Paths and tools from a completed --notemp end-to-end integration run."""

    results_dir: Path
    samtools_bin: Path
    masked_ref_id: str
    unmasked_ref_id: str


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
    sheet_path.write_text(
        "sample,reference_fasta,respro_db,bed,r1,r2\n"
        f"sample_trimmed,{FIXTURE_FASTA},{respro_db},{FIXTURE_BED},{FIXTURE_R1},{FIXTURE_R2}\n"
        f"sample_untrimmed,{FIXTURE_FASTA},,,{FIXTURE_R1},{FIXTURE_R2}\n",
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


def _assert_non_empty_files(root: Path, rel_paths: list[str]) -> None:
    """Assert every expected relative file exists under root and has non-zero size."""
    missing = [rel for rel in rel_paths if not (root / rel).is_file()]
    empty = [rel for rel in rel_paths if (root / rel).is_file() and (root / rel).stat().st_size == 0]
    assert not missing, f"Missing expected pipeline outputs: {missing}"
    assert not empty, f"Empty expected pipeline outputs: {empty}"


def _normalize_variant_row(row: list[str]) -> tuple[str, int, str, str, str, int, float]:
    """Normalize a [CHROM, POS, REF, ALT, FILTER, DP, AF] row for exact VCF-to-TSV comparison."""
    return (row[0], int(row[1]), row[2], row[3], row[4], int(row[5]), float(row[6]))


def _parse_vcf_rows(vcf_path: Path) -> tuple[list[str], list[tuple[str, int, str, str, str, int, float]]]:
    """Return VCF meta-header lines and normalized (CHROM, POS, REF, ALT, FILTER, DP, AF) rows."""
    meta_lines: list[str] = []
    rows: list[tuple[str, int, str, str, str, int, float]] = []
    with vcf_path.open(encoding="utf-8") as handle:
        for raw_line in handle:
            line = raw_line.rstrip("\n")
            if not line:
                continue
            if line.startswith("##"):
                meta_lines.append(line)
            elif line.startswith("#CHROM"):
                continue
            else:
                fields = line.split("\t")
                info = dict(
                    token.split("=", 1) for token in fields[7].split(";") if "=" in token
                )
                rows.append(
                    _normalize_variant_row(
                        [fields[0], fields[1], fields[3], fields[4], fields[6], info["DP"], info["AF"]]
                    )
                )
    return meta_lines, rows


def _read_primers(bed_path: Path) -> list[PrimerInterval]:
    """Parse 6-column primer BED entries."""
    primers: list[PrimerInterval] = []
    for line in bed_path.read_text(encoding="utf-8").splitlines():
        if not line.strip() or line.startswith(("#", "track", "browser")):
            continue
        contig, start, end, name, _pool, strand = line.split("\t")[:6]
        primers.append(PrimerInterval(contig, int(start), int(end), name, strand))
    return primers


def _bam_depth_by_position(samtools_bin: Path, bam_path: Path) -> dict[str, dict[int, int]]:
    """Compute 1-based per-position total depth across all reference bases via samtools depth."""
    proc = _run_checked(
        [str(samtools_bin), "depth", "-aa", "-d", "0", "-Q", "0", "-q", "0", str(bam_path)],
        cwd=bam_path.parent,
        label=f"samtools depth {bam_path.name}",
    )
    depths: dict[str, dict[int, int]] = {}
    for line in proc.stdout.splitlines():
        contig, pos_str, depth_str = line.split("\t")
        depths.setdefault(contig, {})[int(pos_str)] = int(depth_str)
    return depths


def _count_strand_matched_primer_ends(
    samtools_bin: Path,
    bam_path: Path,
    primers: list[PrimerInterval],
) -> tuple[int, int]:
    """Count primary forward reads starting in '+' primers and reverse reads ending in '-' primers."""
    proc = _run_checked(
        [str(samtools_bin), "view", "-F", "2308", str(bam_path)],
        cwd=bam_path.parent,
        label=f"samtools view {bam_path.name}",
    )
    primers_by_contig: dict[str, list[PrimerInterval]] = {}
    for primer in primers:
        primers_by_contig.setdefault(primer.contig, []).append(primer)

    fwd_in_left = 0
    rev_in_right = 0
    for line in proc.stdout.splitlines():
        cols = line.split("\t")
        is_rev = bool(int(cols[1]) & 16)
        pos0 = int(cols[3]) - 1
        ref_len = sum(int(length) for length, _ in CIGAR_REF_RE.findall(cols[5]))
        end0 = pos0 + ref_len
        for primer in primers_by_contig.get(cols[2], ()):
            if not is_rev and primer.strand == "+" and primer.start <= pos0 < primer.end:
                fwd_in_left += 1
            elif is_rev and primer.strand == "-" and primer.start < end0 <= primer.end:
                rev_in_right += 1
    return fwd_in_left, rev_in_right


def _load_consensus_by_contig(consensus_path: Path) -> dict[str, str]:
    """Load consensus FASTA records keyed by canonical HSV-1 contig name."""
    seqs: dict[str, str] = {}
    for rec in SeqIO.parse(str(consensus_path), "fasta"):
        for contig in EXPECTED_CONTIGS:
            if contig in rec.id:
                seqs[contig] = str(rec.seq).upper()
    assert set(seqs.keys()) == set(EXPECTED_CONTIGS)
    return seqs


@pytest.fixture(scope="module")
def pipeline_run(
    request: pytest.FixtureRequest,
    tmp_path_factory: pytest.TempPathFactory,
) -> PipelineRunResult:
    """Execute the complete AmpliconFlow pipeline once with --notemp on the scrubbed HSV-1 fixture."""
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
            "--notemp",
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

    return PipelineRunResult(
        results_dir=results_dir,
        samtools_bin=samtools_bin,
        masked_ref_id=build_ref_id(str(FIXTURE_FASTA), str(FIXTURE_BED)),
        unmasked_ref_id=build_ref_id(str(FIXTURE_FASTA)),
    )


class TestPipelineOutputsPresent:
    """Verify every expected final and temp() intermediate file is created and non-empty."""

    def test_reference_and_run_level_outputs_are_present_and_non_empty(
        self,
        pipeline_run: PipelineRunResult,
    ) -> None:
        expected = [
            f"references/{pipeline_run.masked_ref_id}/{pipeline_run.masked_ref_id}.masked.fasta",
            *[
                f"references/{pipeline_run.masked_ref_id}/{pipeline_run.masked_ref_id}.masked.fasta{suffix}"
                for suffix in INDEX_SUFFIXES
            ],
            f"references/{pipeline_run.unmasked_ref_id}/{pipeline_run.unmasked_ref_id}.unmasked.fasta",
            *[
                f"references/{pipeline_run.unmasked_ref_id}/{pipeline_run.unmasked_ref_id}.unmasked.fasta{suffix}"
                for suffix in INDEX_SUFFIXES
            ],
            "bamdash_dirs.txt",
            "references.txt",
            "variants.txt",
            "respro_reports.txt",
            "report_config.yaml",
            "report_summary.html",
        ]
        _assert_non_empty_files(pipeline_run.results_dir, expected)

    @pytest.mark.parametrize("sample", SAMPLES)
    def test_per_sample_final_and_temp_outputs_are_present_and_non_empty(
        self,
        pipeline_run: PipelineRunResult,
        sample: str,
    ) -> None:
        expected = [
            # QC temps + final
            f"{sample}/qc/{sample}_R1.fastq.gz",
            f"{sample}/qc/{sample}_R2.fastq.gz",
            f"{sample}/qc/{sample}.json",
            f"{sample}/{sample}.fastp.html",
            # Mapping temps + final
            f"{sample}/mapping/{sample}.sorted.bam",
            f"{sample}/mapping/{sample}.sorted.filtered.bam",
            f"{sample}/mapping/{sample}.sorted.filtered.bam.bai",
            f"{sample}/{sample}.bam",
            f"{sample}/{sample}.bam.bai",
            # Consensus + variant finals
            f"{sample}/{sample}.consensus.fasta",
            f"{sample}/{sample}.vcf",
            f"{sample}/{sample}_variants.tsv",
            # BAMdash temp dir outputs + final
            f"{sample}/.bamdash/{sample}_plot.html",
            f"{sample}/{sample}_plot.html",
        ]
        for ref in EXPECTED_CONTIGS:
            expected.extend(
                [
                    f"{sample}/mapping/{sample}_{ref}.sorted.filtered.bam",
                    f"{sample}/mapping/{sample}_{ref}.sorted.filtered.bam.bai",
                    f"{sample}/consensus/{sample}_{ref}_consensus.fa",
                    f"{sample}/consensus/{sample}_{ref}_consensus.qual.txt",
                    f"{sample}/variants/{sample}_{ref}_temp_ref_file.fasta",
                    f"{sample}/variants/{sample}_{ref}_temp_ref_file.fasta.fai",
                    f"{sample}/variants/{sample}_{ref}.ivar.tsv",
                    f"{sample}/variants/{sample}_{ref}.ivar.vcf",
                    f"{sample}/variants/{sample}_{ref}.ivar.lofreq_filtered.vcf",
                    f"{sample}/variants/{sample}_{ref}.ivar.lofreq_filtered.vcf.gz",
                    f"{sample}/variants/{sample}_{ref}.ivar.lofreq_filtered.vcf.gz.csi",
                    f"{sample}/variants/{sample}_{ref}.ivar.lofreq_filtered.normalized.vcf.gz",
                    f"{sample}/variants/{sample}_{ref}.ivar.lofreq_filtered.normalized.vcf.gz.tbi",
                    f"{sample}/.bamdash/{sample}_plot_{ref}.svg",
                    f"{sample}/.bamdash/{sample}_plot_{ref}_bam_stats.tabular",
                    f"{sample}/.bamdash/{sample}_plot_{ref}_vcf_data_0.tabular",
                ]
            )
        _assert_non_empty_files(pipeline_run.results_dir, expected)

    def test_branch_specific_outputs_present_for_trimmed_and_absent_for_untrimmed(
        self,
        pipeline_run: PipelineRunResult,
    ) -> None:
        trimmed_only = [
            "sample_trimmed/sample_trimmed.amplicons.bed",
            "sample_trimmed/sample_trimmed.respro.html",
            "sample_trimmed/sample_trimmed.respro.report.pdf",
            "sample_trimmed/sample_trimmed.respro.results.json",
            "sample_trimmed/sample_trimmed.respro.results.tsv",
        ]
        for ref in EXPECTED_CONTIGS:
            trimmed_only.extend(
                [
                    f"sample_trimmed/mapping/sample_trimmed_{ref}.temp.bam",
                    f"sample_trimmed/mapping/sample_trimmed_{ref}.sorted.filtered.trimmed.bam",
                    f"sample_trimmed/mapping/sample_trimmed_{ref}.sorted.filtered.trimmed.bam.bai",
                    f"sample_trimmed/.bamdash/sample_trimmed_plot_{ref}_bed_data_0.tabular",
                    f"sample_trimmed/.bamdash/sample_trimmed_plot_{ref}_bed_data_1.tabular",
                ]
            )
        _assert_non_empty_files(pipeline_run.results_dir, trimmed_only)

        respro_pdf = pipeline_run.results_dir / "sample_trimmed/sample_trimmed.respro.report.pdf"
        assert respro_pdf.read_bytes().startswith(b"%PDF-")

        untrimmed_dir = pipeline_run.results_dir / "sample_untrimmed"
        assert list(untrimmed_dir.glob("*.respro*")) == []
        assert list(untrimmed_dir.glob("*.amplicons.bed")) == []
        assert list((untrimmed_dir / "mapping").glob("*.trimmed.bam*")) == []


class TestPipelineOutputCorrectness:
    """Verify exact variant/consensus stability, primer trimming, low-coverage masking, and variant reflection."""

    @pytest.mark.parametrize("sample", SAMPLES)
    def test_final_variants_match_expected_exactly(
        self,
        pipeline_run: PipelineRunResult,
        sample: str,
    ) -> None:
        tsv_path = pipeline_run.results_dir / sample / f"{sample}_variants.tsv"
        expected_tsv = EXPECTED_OUTPUT_DIR / f"{sample}_variants.tsv"
        assert tsv_path.read_text(encoding="utf-8") == expected_tsv.read_text(encoding="utf-8")

        vcf_path = pipeline_run.results_dir / sample / f"{sample}.vcf"
        meta_lines, vcf_rows = _parse_vcf_rows(vcf_path)
        assert any(line.startswith("##fileformat=VCFv4.2") for line in meta_lines)

        with tsv_path.open(encoding="utf-8", newline="") as handle:
            tsv_rows = list(csv.reader(handle, delimiter="\t"))
        assert tsv_rows[0] == EXPECTED_TSV_HEADER
        assert vcf_rows == [_normalize_variant_row(row) for row in tsv_rows[1:]]

    def test_bam_alignments_are_trimmed_at_primer_positions(
        self,
        pipeline_run: PipelineRunResult,
    ) -> None:
        primers = _read_primers(FIXTURE_BED)
        trimmed_bam = pipeline_run.results_dir / "sample_trimmed/sample_trimmed.bam"
        untrimmed_bam = pipeline_run.results_dir / "sample_untrimmed/sample_untrimmed.bam"

        # No unmapped reads in either final BAM.
        for bam in (trimmed_bam, untrimmed_bam):
            idxstats = _run_checked(
                [str(pipeline_run.samtools_bin), "idxstats", str(bam)],
                cwd=pipeline_run.results_dir,
                label=f"samtools idxstats {bam.name}",
            )
            unmapped_total = sum(int(line.split("\t")[3]) for line in idxstats.stdout.splitlines())
            assert unmapped_total == 0

        trimmed_depths = _bam_depth_by_position(pipeline_run.samtools_bin, trimmed_bam)
        untrimmed_depths = _bam_depth_by_position(pipeline_run.samtools_bin, untrimmed_bam)

        # Outer primers are completely trimmed/masked to zero depth in sample_trimmed, covered in sample_untrimmed.
        outer_primer_names = {"UL23_0_LEFT", "UL23_3_RIGHT", "UL30_0_LEFT", "UL30_9_RIGHT"}
        for primer in primers:
            tr_vals = [trimmed_depths[primer.contig][pos] for pos in range(primer.start + 1, primer.end + 1)]
            un_vals = [untrimmed_depths[primer.contig][pos] for pos in range(primer.start + 1, primer.end + 1)]
            assert sum(tr_vals) < sum(un_vals), (
                f"Expected lower trimmed depth across primer {primer.name}: "
                f"trimmed={sum(tr_vals)} vs untrimmed={sum(un_vals)}"
            )
            if primer.name in outer_primer_names:
                assert max(tr_vals) == 0, f"Outer primer {primer.name} not trimmed to 0 depth"
                assert min(un_vals) > 0, f"Expected untrimmed coverage across outer primer {primer.name}"

        # No primary read ends remain untrimmed inside matching-strand primer coordinates.
        tr_fwd, tr_rev = _count_strand_matched_primer_ends(pipeline_run.samtools_bin, trimmed_bam, primers)
        un_fwd, un_rev = _count_strand_matched_primer_ends(pipeline_run.samtools_bin, untrimmed_bam, primers)
        assert tr_fwd == 0 and tr_rev == 0, (
            f"Untrimmed primer ends remain in sample_trimmed.bam: fwd={tr_fwd}, rev={tr_rev}"
        )
        assert un_fwd > 0 and un_rev > 0

    @pytest.mark.parametrize("sample", SAMPLES)
    def test_final_bams_exclude_supplementary_alignments(
        self,
        pipeline_run: PipelineRunResult,
        sample: str,
    ) -> None:
        bam_path = pipeline_run.results_dir / sample / f"{sample}.bam"
        proc = _run_checked(
            [str(pipeline_run.samtools_bin), "view", "-c", "-f", "2048", str(bam_path)],
            cwd=pipeline_run.results_dir,
            label=f"samtools view -c -f 2048 {bam_path.name}",
        )
        assert int(proc.stdout.strip()) == 0, (
            f"Expected 0 supplementary (FLAG 2048) alignments in {bam_path.name}, "
            f"found {proc.stdout.strip()}"
        )

    @pytest.mark.parametrize("sample", SAMPLES)
    def test_consensus_matches_expected_exactly(
        self,
        pipeline_run: PipelineRunResult,
        sample: str,
    ) -> None:
        consensus_path = pipeline_run.results_dir / sample / f"{sample}.consensus.fasta"
        expected_consensus = EXPECTED_OUTPUT_DIR / f"{sample}.consensus.fasta"
        assert consensus_path.read_text(encoding="utf-8") == expected_consensus.read_text(encoding="utf-8")

    @pytest.mark.parametrize("sample", SAMPLES)
    def test_consensus_masks_low_coverage_and_incorporates_called_variants(
        self,
        pipeline_run: PipelineRunResult,
        sample: str,
    ) -> None:
        bam_path = pipeline_run.results_dir / sample / f"{sample}.bam"
        consensus_path = pipeline_run.results_dir / sample / f"{sample}.consensus.fasta"
        tsv_path = pipeline_run.results_dir / sample / f"{sample}_variants.tsv"

        consensus_by_contig = _load_consensus_by_contig(consensus_path)
        depths = _bam_depth_by_position(pipeline_run.samtools_bin, bam_path)

        with tsv_path.open(encoding="utf-8", newline="") as handle:
            variant_rows = list(csv.DictReader(handle, delimiter="\t"))

        # Track coordinate shifts introduced by consensus insertions (AF >= 0.75).
        ins_offsets: dict[str, list[tuple[int, int]]] = {contig: [] for contig in EXPECTED_CONTIGS}
        for row in variant_rows:
            if len(row["ALT"]) > len(row["REF"]) and float(row["AF"]) >= CONSENSUS_MIN_AF:
                ins_offsets[row["CHROM"]].append((int(row["POS"]), len(row["ALT"]) - len(row["REF"])))

        # 1. Every reference position with depth < CONSENSUS_MIN_DEPTH is masked to 'N', and >= is called non-'N'.
        low_depth_count = 0
        for contig in EXPECTED_CONTIGS:
            cons_seq = consensus_by_contig[contig]
            for pos, depth in depths[contig].items():
                shift = sum(delta for ins_pos, delta in ins_offsets[contig] if ins_pos < pos)
                base = cons_seq[pos - 1 + shift]
                if depth < CONSENSUS_MIN_DEPTH:
                    low_depth_count += 1
                    assert base == "N", (
                        f"{sample} {contig}:{pos} has depth {depth} < {CONSENSUS_MIN_DEPTH} but base={base!r}"
                    )
                else:
                    assert base != "N", (
                        f"{sample} {contig}:{pos} has depth {depth} >= {CONSENSUS_MIN_DEPTH} but masked as 'N'"
                    )
        assert low_depth_count > 0, f"Expected genuine low-coverage positions in {sample} to verify N-masking"

        # 2. Every consensus-level variant (AF >= 0.75, SNPs and indels) is reflected in the consensus.
        consensus_variants = [row for row in variant_rows if float(row["AF"]) >= CONSENSUS_MIN_AF]
        assert len(consensus_variants) > 0
        for row in consensus_variants:
            contig = row["CHROM"]
            pos = int(row["POS"])
            alt = row["ALT"].upper()
            shift = sum(delta for ins_pos, delta in ins_offsets[contig] if ins_pos < pos)
            observed = consensus_by_contig[contig][pos - 1 + shift : pos - 1 + shift + len(alt)]
            assert observed == alt, (
                f"{sample} {contig}:{pos} expected consensus {alt!r} (AF={row['AF']}), got {observed!r}"
            )

    def test_untrimmed_subconsensus_variant_yields_iupac_ambiguity(
        self,
        pipeline_run: PipelineRunResult,
    ) -> None:
        consensus_path = pipeline_run.results_dir / "sample_untrimmed/sample_untrimmed.consensus.fasta"
        tsv_path = pipeline_run.results_dir / "sample_untrimmed/sample_untrimmed_variants.tsv"
        consensus_by_contig = _load_consensus_by_contig(consensus_path)
        with tsv_path.open(encoding="utf-8", newline="") as handle:
            variant_rows = list(csv.DictReader(handle, delimiter="\t"))

        # Known sub-consensus variant HSV_1_UL30:1246 T>C (AF < 0.75, DP >= 20) yields IUPAC ambiguity 'Y'.
        shift_1246 = sum(
            len(row["ALT"]) - len(row["REF"])
            for row in variant_rows
            if row["CHROM"] == "HSV_1_UL30"
            and len(row["ALT"]) > len(row["REF"])
            and float(row["AF"]) >= CONSENSUS_MIN_AF
            and int(row["POS"]) < 1246
        )
        assert consensus_by_contig["HSV_1_UL30"][1246 - 1 + shift_1246] == "Y"

    def test_respro_and_summary_report_contain_expected_sample_content(
        self,
        pipeline_run: PipelineRunResult,
    ) -> None:
        respro_html = (
            pipeline_run.results_dir / "sample_trimmed/sample_trimmed.respro.html"
        ).read_text(encoding="utf-8")
        assert "sample_trimmed" in respro_html
        assert "UL23" in respro_html and "UL30" in respro_html

        respro_json = json.loads(
            (pipeline_run.results_dir / "sample_trimmed/sample_trimmed.respro.results.json").read_text(
                encoding="utf-8"
            )
        )
        assert respro_json

        summary_html = (pipeline_run.results_dir / "report_summary.html").read_text(encoding="utf-8")
        assert "sample_trimmed" in summary_html
        assert "sample_untrimmed" in summary_html
        assert "sample_trimmed/sample_trimmed.respro.html" in summary_html
