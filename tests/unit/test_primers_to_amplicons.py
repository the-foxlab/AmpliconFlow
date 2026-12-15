from pathlib import Path

import pytest

from workflow.scripts.primers_to_amplicons import (
    BedEntry,
    build_amplicons,
    convert_primer_bed,
    read_primer_bed,
)


@pytest.fixture
def primer_bed(tmp_path: Path) -> Path:
    path = tmp_path / "primers.bed"
    path.write_text(
        "HSV_1_UL23\t0\t18\tUL23_0_LEFT\t1\t+\n"
        "HSV_1_UL23\t485\t506\tUL23_0_RIGHT\t1\t-\n"
        "HSV_1_UL23\t281\t301\tUL23_1_LEFT\t2\t+\n"
        "HSV_1_UL23\t840\t861\tUL23_1_RIGHT\t2\t-\n"
        "HSV_1_UL30\t0\t19\tUL30_0_LEFT\t1\t+\n"
        "HSV_1_UL30\t402\t426\tUL30_0_RIGHT\t1\t-\n"
    )
    return path


def test_build_amplicons_merges_primer_pairs(primer_bed: Path) -> None:
    amplicons = build_amplicons(read_primer_bed(primer_bed))

    assert amplicons == [
        BedEntry("HSV_1_UL23", 0, 506, "UL23_0", 1, "+"),
        BedEntry("HSV_1_UL23", 281, 861, "UL23_1", 1, "+"),
        BedEntry("HSV_1_UL30", 0, 426, "UL30_0", 1, "+"),
    ]


def test_convert_primer_bed_writes_bed_file(primer_bed: Path, tmp_path: Path) -> None:
    output = tmp_path / "amplicons.bed"

    convert_primer_bed(primer_bed, output)

    assert output.read_text().splitlines() == [
        "HSV_1_UL23\t0\t506\tUL23_0\t1\t+",
        "HSV_1_UL23\t281\t861\tUL23_1\t1\t+",
        "HSV_1_UL30\t0\t426\tUL30_0\t1\t+",
    ]


def test_odd_number_of_entries_raises(tmp_path: Path) -> None:
    path = tmp_path / "odd.bed"
    path.write_text(
        "ref\t0\t18\tA_0_LEFT\t1\t+\n"
        "ref\t485\t506\tA_0_RIGHT\t1\t-\n"
        "ref\t900\t910\tA_1_LEFT\t1\t+\n"
    )

    with pytest.raises(ValueError, match="even number of entries"):
        build_amplicons(read_primer_bed(path))
