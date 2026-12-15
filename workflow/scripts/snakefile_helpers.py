"""Utility functions shared by the Snakemake workflow.

These helpers keep parsing and hashing logic out of the `Snakefile` so the
workflow rules stay focused on rule definitions.
"""

from __future__ import annotations

import csv
import hashlib
import re
from collections.abc import Iterable, Mapping
from pathlib import Path
from typing import Any

from Bio import SeqIO


def hashfile(file_names: list[str]) -> str:
    """Compute a SHA256 digest across one or more files.

    Files are read in chunks to avoid loading large references into memory.
    """

    buffer_size = 65536
    sha256 = hashlib.sha256()

    for file_name in file_names:
        with open(file_name, "rb") as handle:
            while True:
                data = handle.read(buffer_size)
                if not data:
                    break
                sha256.update(data)

    return sha256.hexdigest()


def is_missing(value: Any) -> bool:
    """Return True if a value should be treated as missing."""

    if value is None:
        return True
    text = str(value).strip()
    return not text or text.lower() == "nan"


def read_fasta_names(fasta_path: str) -> list[str]:
    """Return unique FASTA record IDs from a FASTA file."""

    names: list[str] = []
    seen: set[str] = set()
    with open(fasta_path) as handle:
        for record in SeqIO.parse(handle, "fasta"):
            name = record.id
            if name in seen:
                raise ValueError(f"Duplicate FASTA record name '{name}' in {fasta_path}")
            seen.add(name)
            names.append(name)
    if not names:
        raise ValueError(f"No FASTA records found in {fasta_path}")
    return names


def read_bed_names(bed_path: str) -> list[str]:
    """Read unique reference names from the first BED column."""

    names: list[str] = []
    seen: set[str] = set()
    with open(bed_path) as handle:
        for line in handle:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            name = parts[0].strip()
            if not name:
                continue
            if name not in seen:
                seen.add(name)
                names.append(name)
    return names


def load_samples_from_sheet(sample_sheet: str) -> dict[str, dict[str, Any]]:
    """Load and validate the pipeline sample sheet into an internal map."""

    samples: dict[str, dict[str, Any]] = {}
    required_columns = {"sample", "reference_fasta", "r1", "r2"}

    with open(sample_sheet, newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle, delimiter=",")
        if not reader.fieldnames:
            raise ValueError("sample_sheet must contain columns: sample, reference_fasta, r1, r2")

        reader.fieldnames = [col.strip() for col in reader.fieldnames]
        columns = set(reader.fieldnames)
        if not required_columns.issubset(columns):
            raise ValueError("sample_sheet must contain columns: sample, reference_fasta, r1, r2")

        has_bed_column = "bed" in columns
        has_respro_db_column = "respro_db" in columns

        for raw_row in reader:
            row = {
                key: (value.strip() if isinstance(value, str) else "")
                for key, value in raw_row.items()
                if key is not None
            }
            sample = row.get("sample", "")
            if is_missing(sample):
                continue

            reference_fasta = row.get("reference_fasta", "")
            r1 = row.get("r1", "")
            r2 = row.get("r2", "")
            bed = row.get("bed", "") if has_bed_column else ""
            respro_db = row.get("respro_db", "") if has_respro_db_column else ""

            if is_missing(reference_fasta) or is_missing(r1) or is_missing(r2):
                raise ValueError(f"Sample '{sample}' has missing reference_fasta, r1 or r2 in sample_sheet")

            if sample in samples:
                raise ValueError(f"Duplicate sample in sample_sheet: '{sample}'")

            reference_names = read_fasta_names(reference_fasta)
            bed_names: list[str] = []
            if not is_missing(bed):
                bed_names = read_bed_names(bed)
                unknown_bed_names = sorted(set(bed_names) - set(reference_names))
                if unknown_bed_names:
                    raise ValueError(
                        f"BED file for sample '{sample}' contains references not present in FASTA: {unknown_bed_names}"
                    )

            effective_references = bed_names if bed_names else reference_names
            if not effective_references:
                raise ValueError(f"Sample '{sample}' has no usable references after FASTA/BED parsing")

            samples[sample] = {
                "reference_fasta": reference_fasta,
                "bed": "" if is_missing(bed) else bed,
                "respro_db": "" if is_missing(respro_db) else respro_db,
                "r1": r1,
                "r2": r2,
                "references": effective_references,
                "reference_hash": hashfile([reference_fasta]) if is_missing(bed) else hashfile([reference_fasta, bed]),
            }

    if not samples:
        raise ValueError("sample_sheet was provided but no samples were parsed")
    return samples


def load_samples(cfg: Mapping[str, Any]) -> dict[str, dict[str, Any]]:
    """Load sample map from config values."""

    sample_sheet = cfg.get("sample_sheet")
    if not sample_sheet:
        raise ValueError("sample_sheet is required")
    return load_samples_from_sheet(sample_sheet)


def append_res_dir(res_dir: str, path_fragment: str) -> str:
    """Join a path fragment under the workflow result directory."""

    return str(Path(res_dir) / path_fragment)


def build_bwa_file_names(sample_entry: Mapping[str, Any], res_dir: str) -> dict[str, str]:
    """Build all reference index paths needed by BWA and samtools."""

    hash_value = str(sample_entry["reference_hash"])
    ref_type = "masked" if sample_entry["bed"] else "unmasked"
    ref = append_res_dir(res_dir, f"references/{hash_value}/{hash_value}.{ref_type}.fasta")
    return {
        "ref": ref,
        "ref_fai": f"{ref}.fai",
        "ref_amb": f"{ref}.amb",
        "ref_ann": f"{ref}.ann",
        "ref_bwt": f"{ref}.bwt",
        "ref_pac": f"{ref}.pac",
        "ref_sa": f"{ref}.sa",
    }


def build_wildcard_regex(values: Iterable[str]) -> str:
    """Build a longest-first escaped regex alternation for Snakemake wildcard constraints."""

    ordered = sorted(set(values), key=lambda value: (-len(value), value))
    return "|".join(re.escape(value) for value in ordered)


def all_bwa_files(wildcards: Any, samples_map: Mapping[str, Any], res_dir: str) -> dict[str, str]:
    """Return all BWA/samtools reference index paths for a sample."""

    return build_bwa_file_names(samples_map[wildcards.sample], res_dir)


def respro_db_file(wildcards: Any, samples_map: Mapping[str, Any]) -> str:
    """Return the configured ResistanceProfiler database path for a sample, or an empty string."""

    return samples_map[wildcards.sample].get("respro_db") or ""


def indexed_reference_fasta(wildcards: Any, samples_map: Mapping[str, Any], res_dir: str) -> str:
    """Return the staged reference FASTA path for a sample."""

    return build_bwa_file_names(samples_map[wildcards.sample], res_dir)["ref"]


def indexed_reference_fasta_index(wildcards: Any, samples_map: Mapping[str, Any], res_dir: str) -> str:
    """Return the staged reference FASTA index (.fai) path for a sample."""

    return build_bwa_file_names(samples_map[wildcards.sample], res_dir)["ref_fai"]


def masking_input(wildcards: Any, hash_to_files: Mapping[str, list[str | None]]) -> dict[str, str]:
    """Resolve FASTA and BED inputs for mask_reference from a reference hash."""

    fasta_fn, bed_fn = hash_to_files[wildcards.hash_value]
    if not bed_fn or not fasta_fn:
        raise ValueError(
            f"Reference {fasta_fn} has no BED file, but mask_reference was triggered"
        )
    return {"ref": fasta_fn, "bed": bed_fn}


def unmasked_reference_fasta(wildcards: Any, hash_to_files: Mapping[str, list[str | None]]) -> str:
    """Resolve the raw FASTA input for copy_reference from a reference hash."""

    fasta_fn, bed_fn = hash_to_files[wildcards.hash_value]
    if bed_fn or not fasta_fn:
        raise ValueError(
            f"Reference {wildcards.hash_value} has a BED file, "
            "but mask_reference was not triggered"
        )
    return fasta_fn


def bam_input_for_reference(wildcards: Any, samples_map: Mapping[str, Any], res_dir: str) -> str:
    """Select the primer-trimmed or untrimmed per-reference BAM path for downstream rules."""

    suffix = (
        "sorted.filtered.trimmed.bam"
        if samples_map[wildcards.sample]["bed"]
        else "sorted.filtered.bam"
    )
    return append_res_dir(
        res_dir,
        f"{wildcards.sample}/mapping/{wildcards.sample}_{wildcards.reference}.{suffix}",
    )


def all_bams_for_sample(wildcards: Any, samples_map: Mapping[str, Any], res_dir: str) -> list[str]:
    """Return all per-reference BAM paths (trimmed if BED is set, else untrimmed) for a sample."""

    suffix = (
        "sorted.filtered.trimmed.bam"
        if samples_map[wildcards.sample]["bed"]
        else "sorted.filtered.bam"
    )
    return [
        append_res_dir(
            res_dir,
            f"{wildcards.sample}/mapping/{wildcards.sample}_{reference}.{suffix}",
        )
        for reference in samples_map[wildcards.sample]["references"]
    ]


def format_snpsift_fields(cfg: Mapping[str, Any]) -> str:
    """Return the shell-quoted SnpSift extractFields column list from config."""

    fields = cfg.get(
        "snpsift_extract_fields",
        ["CHROM", "POS", "REF", "ALT", "FILTER", "DP", "AF"],
    )
    return " ".join(f"'{field}'" for field in fields)


def amplicon_bed_input(wildcards: Any, samples_map: Mapping[str, Any], res_dir: str) -> str | list[str]:
    """Return the derived amplicon BED path when a primer BED is configured, else empty list."""

    if samples_map[wildcards.sample]["bed"]:
        return append_res_dir(res_dir, f"{wildcards.sample}/{wildcards.sample}.amplicons.bed")
    return []
