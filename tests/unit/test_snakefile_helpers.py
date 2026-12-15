"""Tests for sample-sheet parsing and whitespace handling in snakefile_helpers."""

from __future__ import annotations

import re
from pathlib import Path
from types import SimpleNamespace

import pytest

from workflow.scripts.snakefile_helpers import (
    Sample,
    WorkflowContext,
    build_ref_id,
    build_wildcard_regex,
    load_samples_from_sheet,
)


@pytest.fixture
def make_sample_fixtures(tmp_path: Path):
    """Create minimal FASTA, BED, FASTQ, and ResPro files for sample-sheet tests."""

    def _factory() -> dict[str, Path]:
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

        return {
            "fasta": fasta,
            "bed": bed,
            "r1": r1,
            "r2": r2,
            "respro_db": respro_db,
        }

    return _factory


class TestLoadSamplesFromSheetWhitespace:
    """Verify load_samples_from_sheet strips whitespace from headers and cell values."""

    def test_parses_bed_and_respro_db_when_headers_and_cells_have_spaces(
        self,
        tmp_path: Path,
        make_sample_fixtures,
    ) -> None:
        # Arrange
        files = make_sample_fixtures()
        sheet = tmp_path / "spaced_samples.csv"
        sheet.write_text(
            "sample, reference_fasta, respro_db, bed, r1, r2\n"
            f" sample_1_trimmed , {files['fasta']} , {files['respro_db']} , "
            f"{files['bed']} , {files['r1']} , {files['r2']} \n",
            encoding="utf-8",
        )

        # Act
        samples = load_samples_from_sheet(str(sheet))

        # Assert
        assert list(samples.keys()) == ["sample_1_trimmed"]
        entry = samples["sample_1_trimmed"]
        assert isinstance(entry, Sample)
        assert entry.name == "sample_1_trimmed"
        assert entry.reference_fasta == str(files["fasta"])
        assert entry.bed == str(files["bed"])
        assert entry.respro_db == str(files["respro_db"])
        assert entry.r1 == str(files["r1"])
        assert entry.r2 == str(files["r2"])
        assert entry.references == ("ref_a",)
        assert entry.ref_id == build_ref_id(str(files["fasta"]), str(files["bed"]))
        assert entry.is_trimmed is True
        assert entry.has_respro_db is True
        assert entry.ref_type == "masked"

    def test_parses_untrimmed_row_with_empty_optional_fields_and_spaces(
        self,
        tmp_path: Path,
        make_sample_fixtures,
    ) -> None:
        # Arrange
        files = make_sample_fixtures()
        sheet = tmp_path / "untrimmed_spaced.csv"
        sheet.write_text(
            " sample , reference_fasta , respro_db , bed , r1 , r2 \n"
            f"sample_untrimmed, {files['fasta']},  ,  , {files['r1']}, {files['r2']}\n",
            encoding="utf-8",
        )

        # Act
        samples = load_samples_from_sheet(str(sheet))

        # Assert
        entry = samples["sample_untrimmed"]
        assert entry.bed == ""
        assert entry.respro_db == ""
        assert entry.references == ("ref_a", "ref_b")
        assert entry.ref_id == build_ref_id(str(files["fasta"]))
        assert entry.is_trimmed is False
        assert entry.has_respro_db is False
        assert entry.ref_type == "unmasked"

    def test_example_sample_sheet_has_no_spaces_after_commas(self) -> None:
        # Arrange
        sheet_path = Path(__file__).resolve().parents[2] / "example_sample_sheet.csv"

        # Act
        lines = sheet_path.read_text(encoding="utf-8").splitlines()

        # Assert
        assert len(lines) >= 2
        for line in lines:
            assert ", " not in line
            assert " ," not in line


class TestBuildWildcardRegex:
    """Verify wildcard regex constraints handle prefixes and regex metacharacters."""

    def test_orders_longer_names_before_prefixes_and_escapes_metacharacters(self) -> None:
        # Arrange
        values = ["sample_1", "sample_1_trimmed", "NC_001806.2"]

        # Act
        pattern = build_wildcard_regex(values)

        # Assert
        assert pattern == r"sample_1_trimmed|NC_001806\.2|sample_1"
        compiled = re.compile(rf"^(?P<sample>{pattern})_(?P<ref>HSV_1)$")
        match = compiled.match("sample_1_trimmed_HSV_1")
        assert match is not None
        assert match.group("sample") == "sample_1_trimmed"
        assert re.fullmatch(pattern, "NC_001806X2") is None


class TestWorkflowContext:
    """Verify WorkflowContext derives workflow state and resolves trimmed vs untrimmed paths."""

    def test_resolves_paths_for_trimmed_and_untrimmed_samples(
        self,
        tmp_path: Path,
        make_sample_fixtures,
    ) -> None:
        # Arrange
        files = make_sample_fixtures()
        sheet = tmp_path / "mixed_samples.csv"
        sheet.write_text(
            "sample,reference_fasta,respro_db,bed,r1,r2\n"
            f"s_trimmed,{files['fasta']},{files['respro_db']},{files['bed']},{files['r1']},{files['r2']}\n"
            f"s_untrimmed,{files['fasta']},,,{files['r1']},{files['r2']}\n",
            encoding="utf-8",
        )
        ctx = WorkflowContext.from_config({"sample_sheet": str(sheet), "results_dir": "out"})
        trimmed_ref_id = ctx.samples_map["s_trimmed"].ref_id
        untrimmed_ref_id = ctx.samples_map["s_untrimmed"].ref_id

        # Act & Assert
        assert ctx.samples == ["s_trimmed", "s_untrimmed"]
        assert ctx.all_references == ["ref_a", "ref_b"]
        assert ctx.res_path("report_summary.html") == "out/report_summary.html"
        assert ctx.samples_map["s_trimmed"].has_respro_db is True
        assert ctx.samples_map["s_untrimmed"].has_respro_db is False
        assert trimmed_ref_id.startswith("reference_")
        assert untrimmed_ref_id.startswith("reference_")
        assert trimmed_ref_id != untrimmed_ref_id

        assert ctx.get_masking_input(SimpleNamespace(ref_id=trimmed_ref_id)) == {
            "ref": str(files["fasta"]),
            "bed": str(files["bed"]),
        }
        assert (
            ctx.get_unmasked_reference_fasta(SimpleNamespace(ref_id=untrimmed_ref_id))
            == str(files["fasta"])
        )
        with pytest.raises(ValueError, match="no BED file"):
            ctx.get_masking_input(SimpleNamespace(ref_id=untrimmed_ref_id))
        with pytest.raises(ValueError, match="has a BED file"):
            ctx.get_unmasked_reference_fasta(SimpleNamespace(ref_id=trimmed_ref_id))

        wc_trimmed = SimpleNamespace(sample="s_trimmed", reference="ref_a")
        wc_untrimmed = SimpleNamespace(sample="s_untrimmed", reference="ref_b")
        assert ctx.get_bam_input(wc_trimmed) == "out/s_trimmed/mapping/s_trimmed_ref_a.sorted.filtered.trimmed.bam"
        assert ctx.get_bam_input(wc_untrimmed) == "out/s_untrimmed/mapping/s_untrimmed_ref_b.sorted.filtered.bam"
        assert ctx.get_all_bams_for_sample(wc_untrimmed) == {
            "bam": [
                "out/s_untrimmed/mapping/s_untrimmed_ref_a.sorted.filtered.bam",
                "out/s_untrimmed/mapping/s_untrimmed_ref_b.sorted.filtered.bam",
            ],
            "bai": [
                "out/s_untrimmed/mapping/s_untrimmed_ref_a.sorted.filtered.bam.bai",
                "out/s_untrimmed/mapping/s_untrimmed_ref_b.sorted.filtered.bam.bai",
            ],
        }
        assert ctx.get_amplicon_bed(wc_trimmed) == "out/s_trimmed/s_trimmed.amplicons.bed"
        assert ctx.get_amplicon_bed(wc_untrimmed) == []
        assert ctx.get_respro_db(wc_trimmed) == str(files["respro_db"])
        assert ctx.get_respro_db(wc_untrimmed) == ""
        assert ctx.get_indexed_reference_fasta(wc_trimmed).endswith(f"{trimmed_ref_id}.masked.fasta")
        assert ctx.get_indexed_reference_fasta_index(wc_untrimmed).endswith(f"{untrimmed_ref_id}.unmasked.fasta.fai")
        bwa_files = ctx.get_bwa_files(wc_trimmed)
        assert set(bwa_files.keys()) == {
            "ref",
            "ref_fai",
            "ref_amb",
            "ref_ann",
            "ref_bwt",
            "ref_pac",
            "ref_sa",
        }
        assert bwa_files["ref"] == f"out/references/{trimmed_ref_id}/{trimmed_ref_id}.masked.fasta"
        assert bwa_files["ref_bwt"] == f"{bwa_files['ref']}.bwt"


