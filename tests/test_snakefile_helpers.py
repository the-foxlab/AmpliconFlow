"""Tests for sample-sheet parsing and whitespace handling in snakefile_helpers."""

from __future__ import annotations

from pathlib import Path
import re

import pytest

from workflow.scripts.snakefile_helpers import (
    build_wildcard_regex,
    hashfile,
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
        assert entry["reference_fasta"] == str(files["fasta"])
        assert entry["bed"] == str(files["bed"])
        assert entry["respro_db"] == str(files["respro_db"])
        assert entry["r1"] == str(files["r1"])
        assert entry["r2"] == str(files["r2"])
        assert entry["references"] == ["ref_a"]
        assert entry["reference_hash"] == hashfile([str(files["fasta"]), str(files["bed"])])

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
        assert entry["bed"] == ""
        assert entry["respro_db"] == ""
        assert entry["references"] == ["ref_a", "ref_b"]
        assert entry["reference_hash"] == hashfile([str(files["fasta"])])

    def test_example_sample_sheet_has_no_spaces_after_commas(self) -> None:
        # Arrange
        sheet_path = Path(__file__).resolve().parent.parent / "example_sample_sheet.csv"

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

