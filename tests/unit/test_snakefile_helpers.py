"""Unit tests for workflow/scripts/snakefile_helpers.py."""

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
    is_missing,
    load_samples_from_sheet,
    read_bed_names,
    read_fasta_names,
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

        alt_bed = tmp_path / "primers_alt.bed"
        alt_bed.write_text(
            "ref_b\t0\t4\tp2_LEFT\t1\t+\nref_b\t8\t12\tp2_RIGHT\t1\t-\n",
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
            "alt_bed": alt_bed,
            "r1": r1,
            "r2": r2,
            "respro_db": respro_db,
        }

    return _factory


class TestBuildRefId:
    """Verify deterministic reference ID derivation from resolved input paths."""

    def test_same_inputs_produce_identical_id(self, make_sample_fixtures) -> None:
        files = make_sample_fixtures()

        first = build_ref_id(str(files["fasta"]), str(files["bed"]))
        second = build_ref_id(str(files["fasta"]), str(files["bed"]))

        assert first == second
        assert re.fullmatch(r"reference_[0-9a-f]{8}", first) is not None

    def test_resolves_equivalent_relative_and_absolute_paths_identically(
        self,
        tmp_path: Path,
        monkeypatch: pytest.MonkeyPatch,
        make_sample_fixtures,
    ) -> None:
        files = make_sample_fixtures()
        monkeypatch.chdir(tmp_path)

        from_abs = build_ref_id(str(files["fasta"]), str(files["bed"]))
        from_rel = build_ref_id("reference.fasta", "./primers.bed")

        assert from_abs == from_rel

    def test_distinguishes_fasta_only_and_different_beds(self, make_sample_fixtures) -> None:
        files = make_sample_fixtures()

        unmasked = build_ref_id(str(files["fasta"]))
        unmasked_empty_bed = build_ref_id(str(files["fasta"]), "")
        masked_a = build_ref_id(str(files["fasta"]), str(files["bed"]))
        masked_b = build_ref_id(str(files["fasta"]), str(files["alt_bed"]))

        assert unmasked == unmasked_empty_bed
        assert len({unmasked, masked_a, masked_b}) == 3

    def test_sanitizes_special_characters_and_falls_back_when_stem_empty(
        self,
        tmp_path: Path,
    ) -> None:
        weird = tmp_path / "my ref (v1)!.fasta"
        weird.write_text(">r1\nACGT\n", encoding="utf-8")
        punct_only = tmp_path / "!!!.fasta"
        punct_only.write_text(">r1\nACGT\n", encoding="utf-8")

        weird_id = build_ref_id(str(weird))
        fallback_id = build_ref_id(str(punct_only))

        assert re.fullmatch(r"my_ref_v1_[0-9a-f]{8}", weird_id) is not None
        assert re.fullmatch(r"ref_[0-9a-f]{8}", fallback_id) is not None


class TestIsMissing:
    """Verify sentinel missing-value detection for CSV fields."""

    @pytest.mark.parametrize(
        ("value", "expected"),
        [
            (None, True),
            ("", True),
            ("   ", True),
            ("nan", True),
            ("NaN", True),
            (" NAN ", True),
            ("value", False),
            ("0", False),
        ],
        ids=["none", "empty", "spaces", "nan_lower", "nan_mixed", "nan_padded", "nonempty", "zero"],
    )
    def test_classifies_missing_values(self, value: object, expected: bool) -> None:
        assert is_missing(value) is expected


class TestReadFastaNames:
    """Verify FASTA header parsing and validation."""

    def test_reads_unique_record_ids_in_order(self, tmp_path: Path) -> None:
        fasta = tmp_path / "multi.fasta"
        fasta.write_text(
            ">contig_1 description here\nACGT\n>contig_2\nTGCA\n",
            encoding="utf-8",
        )

        assert read_fasta_names(str(fasta)) == ["contig_1", "contig_2"]

    def test_rejects_duplicate_record_ids(self, tmp_path: Path) -> None:
        fasta = tmp_path / "dup.fasta"
        fasta.write_text(">dup_ref\nACGT\n>dup_ref\nTGCA\n", encoding="utf-8")

        with pytest.raises(ValueError, match="Duplicate FASTA record name 'dup_ref'"):
            read_fasta_names(str(fasta))

    def test_rejects_empty_fasta(self, tmp_path: Path) -> None:
        fasta = tmp_path / "empty.fasta"
        fasta.write_text("", encoding="utf-8")

        with pytest.raises(ValueError, match="No FASTA records found"):
            read_fasta_names(str(fasta))


class TestReadBedNames:
    """Verify BED reference extraction ignores metadata lines and preserves unique order."""

    def test_ignores_comments_headers_blank_and_short_lines_preserving_order(
        self,
        tmp_path: Path,
    ) -> None:
        bed = tmp_path / "primers.bed"
        bed.write_text(
            "# comment line\n"
            "track name=primers\n"
            "browser position ref_b:1-10\n"
            "\n"
            "too_few_cols\t10\n"
            "ref_b\t0\t10\tp1_LEFT\t1\t+\n"
            "ref_a\t0\t10\tp2_LEFT\t1\t+\n"
            "ref_b\t20\t30\tp1_RIGHT\t1\t-\n"
            "\t0\t10\tempty_chrom\n",
            encoding="utf-8",
        )

        assert read_bed_names(str(bed)) == ["ref_b", "ref_a"]


class TestLoadSamplesFromSheet:
    """Verify sample-sheet loading, whitespace normalization, and input validation."""

    def test_parses_bed_and_respro_db_when_headers_and_cells_have_spaces(
        self,
        tmp_path: Path,
        make_sample_fixtures,
    ) -> None:
        files = make_sample_fixtures()
        sheet = tmp_path / "spaced_samples.csv"
        sheet.write_text(
            "sample, reference_fasta, respro_db, bed, r1, r2\n"
            f" sample_1_trimmed , {files['fasta']} , {files['respro_db']} , "
            f"{files['bed']} , {files['r1']} , {files['r2']} \n",
            encoding="utf-8",
        )

        samples = load_samples_from_sheet(str(sheet))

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
        files = make_sample_fixtures()
        sheet = tmp_path / "untrimmed_spaced.csv"
        sheet.write_text(
            " sample , reference_fasta , respro_db , bed , r1 , r2 \n"
            f"sample_untrimmed, {files['fasta']}, NaN ,  , {files['r1']}, {files['r2']}\n",
            encoding="utf-8",
        )

        samples = load_samples_from_sheet(str(sheet))

        entry = samples["sample_untrimmed"]
        assert entry.bed == ""
        assert entry.respro_db == ""
        assert entry.references == ("ref_a", "ref_b")
        assert entry.ref_id == build_ref_id(str(files["fasta"]))
        assert entry.is_trimmed is False
        assert entry.has_respro_db is False
        assert entry.ref_type == "unmasked"

    def test_rejects_missing_required_columns(self, tmp_path: Path) -> None:
        sheet = tmp_path / "bad_header.csv"
        sheet.write_text("sample,reference_fasta,r1\ns1,ref.fa,r1.fq.gz\n", encoding="utf-8")

        with pytest.raises(ValueError, match="sample_sheet must contain columns"):
            load_samples_from_sheet(str(sheet))

    @pytest.mark.parametrize(
        ("missing_field", "row_template"),
        [
            ("reference_fasta", "s1,,{r1},{r2}\n"),
            ("r1", "s1,{fasta},,{r2}\n"),
            ("r2", "s1,{fasta},{r1},\n"),
        ],
        ids=["missing_fasta", "missing_r1", "missing_r2"],
    )
    def test_rejects_missing_required_cell_values(
        self,
        tmp_path: Path,
        make_sample_fixtures,
        missing_field: str,
        row_template: str,
    ) -> None:
        files = make_sample_fixtures()
        sheet = tmp_path / f"{missing_field}.csv"
        sheet.write_text(
            "sample,reference_fasta,r1,r2\n"
            + row_template.format(fasta=files["fasta"], r1=files["r1"], r2=files["r2"]),
            encoding="utf-8",
        )

        with pytest.raises(ValueError, match="missing reference_fasta, r1 or r2"):
            load_samples_from_sheet(str(sheet))

    def test_rejects_duplicate_sample_names(self, tmp_path: Path, make_sample_fixtures) -> None:
        files = make_sample_fixtures()
        sheet = tmp_path / "dup.csv"
        row = f"dup_sample,{files['fasta']},{files['r1']},{files['r2']}\n"
        sheet.write_text(f"sample,reference_fasta,r1,r2\n{row}{row}", encoding="utf-8")

        with pytest.raises(ValueError, match="Duplicate sample in sample_sheet: 'dup_sample'"):
            load_samples_from_sheet(str(sheet))

    def test_rejects_bed_with_reference_absent_from_fasta(
        self,
        tmp_path: Path,
        make_sample_fixtures,
    ) -> None:
        files = make_sample_fixtures()
        bad_bed = tmp_path / "unknown.bed"
        bad_bed.write_text("unknown_contig\t0\t10\tp1_LEFT\t1\t+\n", encoding="utf-8")
        sheet = tmp_path / "bad_bed.csv"
        sheet.write_text(
            "sample,reference_fasta,bed,r1,r2\n"
            f"s1,{files['fasta']},{bad_bed},{files['r1']},{files['r2']}\n",
            encoding="utf-8",
        )

        with pytest.raises(ValueError, match="unknown_contig"):
            load_samples_from_sheet(str(sheet))

    def test_rejects_sheet_with_no_valid_sample_rows(self, tmp_path: Path) -> None:
        sheet = tmp_path / "empty_rows.csv"
        sheet.write_text("sample,reference_fasta,r1,r2\n,,,\n", encoding="utf-8")

        with pytest.raises(ValueError, match="no samples were parsed"):
            load_samples_from_sheet(str(sheet))

    def test_example_sample_sheet_has_no_spaces_after_commas(self) -> None:
        sheet_path = Path(__file__).resolve().parents[2] / "example_sample_sheet.csv"

        lines = sheet_path.read_text(encoding="utf-8").splitlines()

        assert len(lines) >= 2
        for line in lines:
            assert ", " not in line
            assert " ," not in line


class TestBuildWildcardRegex:
    """Verify wildcard regex constraints handle prefixes and regex metacharacters."""

    def test_orders_longer_names_before_prefixes_and_escapes_metacharacters(self) -> None:
        values = ["sample_1", "sample_1_trimmed", "NC_001806.2"]

        pattern = build_wildcard_regex(values)

        assert pattern == r"sample_1_trimmed|NC_001806\.2|sample_1"
        compiled = re.compile(rf"^(?P<sample>{pattern})_(?P<ref>HSV_1)$")
        match = compiled.match("sample_1_trimmed_HSV_1")
        assert match is not None
        assert match.group("sample") == "sample_1_trimmed"
        assert re.fullmatch(pattern, "NC_001806X2") is None


class TestWorkflowContext:
    """Verify WorkflowContext derives workflow state and resolves trimmed vs untrimmed paths."""

    def test_from_config_requires_sample_sheet(self) -> None:
        with pytest.raises(ValueError, match="sample_sheet is required"):
            WorkflowContext.from_config({})

    def test_deduplicates_shared_ref_id_across_samples(
        self,
        tmp_path: Path,
        make_sample_fixtures,
    ) -> None:
        files = make_sample_fixtures()
        sheet = tmp_path / "shared_ref.csv"
        sheet.write_text(
            "sample,reference_fasta,bed,r1,r2\n"
            f"s1,{files['fasta']},{files['bed']},{files['r1']},{files['r2']}\n"
            f"s2,{files['fasta']},{files['bed']},{files['r1']},{files['r2']}\n",
            encoding="utf-8",
        )

        ctx = WorkflowContext.from_config({"sample_sheet": str(sheet)})

        assert ctx.samples == ["s1", "s2"]
        assert len(ctx.ref_id_to_files) == 1
        assert ctx.samples_map["s1"].ref_id == ctx.samples_map["s2"].ref_id

    def test_resolves_paths_for_trimmed_and_untrimmed_samples(
        self,
        tmp_path: Path,
        make_sample_fixtures,
    ) -> None:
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

        assert ctx.samples == ["s_trimmed", "s_untrimmed"]
        assert ctx.all_references == ["ref_a", "ref_b"]
        assert ctx.res_path("report_summary.html") == "out/report_summary.html"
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
