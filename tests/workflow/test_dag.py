"""Snakemake DAG rule-set, fan-out, deduplication, and config-matrix tests."""

from __future__ import annotations

import pytest

from tests.workflow.conftest import parse_job_stats, requires_snakemake, run_snakemake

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


def _dry_run_job_stats(sheet_path, results_dir, extra_config: list[str] | None = None) -> dict[str, int]:
    """Run Snakemake --dry-run and return parsed rule counts, asserting exit status 0."""
    args = [
        "--dry-run",
        "--quiet",
        "rules",
        "--config",
        f"sample_sheet={sheet_path}",
        f"results_dir={results_dir}",
        *(extra_config or []),
    ]
    result = run_snakemake(args)
    assert result.returncode == 0, f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
    counts = parse_job_stats(result.stdout + "\n" + result.stderr)
    assert counts, f"Could not parse Job stats from output:\n{result.stdout}\n{result.stderr}"
    return counts


@requires_snakemake
class TestTrimmedVsUntrimmedDagBranches:
    """Verify DAG rule selection for primer-trimmed vs untrimmed samples."""

    def test_trimmed_only_sample_schedules_masking_trimming_and_amplicon_bed(
        self,
        make_synthetic_workflow_inputs,
    ) -> None:
        inputs = make_synthetic_workflow_inputs([{"sample": "s_trim", "bed": "bed_a"}])

        counts = _dry_run_job_stats(inputs["sheet"], inputs["results_dir"])

        assert counts.get("mask_reference") == 1
        assert counts.get("trim_bam") == 1
        assert counts.get("primers_to_amplicons") == 1
        assert "copy_reference" not in counts
        assert counts.get("prepare_reference") == 1
        assert counts.get("create_run_report") == 1
        for rule in PER_SAMPLE_CORE_RULES:
            assert counts.get(rule) == 1

    def test_untrimmed_only_sample_schedules_copy_reference_without_trimming(
        self,
        make_synthetic_workflow_inputs,
    ) -> None:
        inputs = make_synthetic_workflow_inputs([{"sample": "s_wgs"}])

        counts = _dry_run_job_stats(inputs["sheet"], inputs["results_dir"])

        assert counts.get("copy_reference") == 1
        assert "mask_reference" not in counts
        assert "trim_bam" not in counts
        assert "primers_to_amplicons" not in counts
        assert counts.get("prepare_reference") == 1
        assert counts.get("create_run_report") == 1
        for rule in PER_SAMPLE_CORE_RULES:
            assert counts.get(rule) == 1

    def test_mixed_trimmed_and_untrimmed_sheet_schedules_both_branches(
        self,
        make_synthetic_workflow_inputs,
    ) -> None:
        inputs = make_synthetic_workflow_inputs(
            [
                {"sample": "s_trim", "bed": "bed_a"},
                {"sample": "s_wgs"},
            ]
        )

        counts = _dry_run_job_stats(inputs["sheet"], inputs["results_dir"])

        assert counts.get("mask_reference") == 1
        assert counts.get("copy_reference") == 1
        assert counts.get("prepare_reference") == 2
        assert counts.get("trim_bam") == 1
        assert counts.get("primers_to_amplicons") == 1
        assert counts.get("create_run_report") == 1
        for rule in PER_SAMPLE_CORE_RULES:
            assert counts.get(rule) == 2


@requires_snakemake
class TestMultiReferenceFanOutAndDeduplication:
    """Verify per-reference fan-out counts and shared reference index deduplication."""

    def test_untrimmed_three_contig_fasta_fans_out_per_reference_rules_three_times(
        self,
        make_synthetic_workflow_inputs,
    ) -> None:
        inputs = make_synthetic_workflow_inputs([{"sample": "s_multi"}])

        counts = _dry_run_job_stats(inputs["sheet"], inputs["results_dir"])

        for rule in PER_REFERENCE_RULES:
            assert counts.get(rule) == 3, f"Expected 3 jobs for {rule}, got {counts.get(rule)}"
        for rule in PER_SAMPLE_CORE_RULES:
            assert counts.get(rule) == 1

    def test_bed_subset_restricts_fan_out_to_bed_contigs(
        self,
        make_synthetic_workflow_inputs,
    ) -> None:
        # FASTA defines 3 contigs (ref_a, ref_b, ref_c); bed_ab targets only ref_a and ref_b.
        inputs = make_synthetic_workflow_inputs([{"sample": "s_subset", "bed": "bed_ab"}])

        counts = _dry_run_job_stats(inputs["sheet"], inputs["results_dir"])

        assert counts.get("trim_bam") == 2
        for rule in PER_REFERENCE_RULES:
            assert counts.get(rule) == 2, f"Expected 2 jobs for {rule}, got {counts.get(rule)}"

    def test_shared_reference_and_bed_across_two_samples_prepares_reference_once(
        self,
        make_synthetic_workflow_inputs,
    ) -> None:
        inputs = make_synthetic_workflow_inputs(
            [
                {"sample": "s1", "bed": "bed_ab"},
                {"sample": "s2", "bed": "bed_ab"},
            ]
        )

        counts = _dry_run_job_stats(inputs["sheet"], inputs["results_dir"])

        assert counts.get("mask_reference") == 1
        assert counts.get("prepare_reference") == 1
        assert counts.get("trim_bam") == 4
        for rule in PER_REFERENCE_RULES:
            assert counts.get(rule) == 4
        for rule in PER_SAMPLE_CORE_RULES:
            assert counts.get(rule) == 2
        assert counts.get("create_run_report") == 1


@requires_snakemake
class TestResproOptionalBranch:
    """Verify profile_with_respro scheduling responds strictly to respro_db presence."""

    def test_omits_profile_with_respro_when_no_sample_has_respro_db(
        self,
        make_synthetic_workflow_inputs,
    ) -> None:
        inputs = make_synthetic_workflow_inputs([{"sample": "s_no_respro", "bed": "bed_a"}])

        counts = _dry_run_job_stats(inputs["sheet"], inputs["results_dir"])

        assert "profile_with_respro" not in counts

    def test_schedules_profile_with_respro_only_for_samples_with_respro_db(
        self,
        make_synthetic_workflow_inputs,
    ) -> None:
        inputs = make_synthetic_workflow_inputs(
            [
                {"sample": "s_with_respro", "bed": "bed_a", "respro_db": "respro_db"},
                {"sample": "s_without_respro", "bed": "bed_a"},
            ]
        )

        counts = _dry_run_job_stats(inputs["sheet"], inputs["results_dir"])

        assert counts.get("profile_with_respro") == 1


@requires_snakemake
class TestDagConfigOverridesAndSchemaRejection:
    """Verify CLI config overrides propagate to shell commands and invalid keys fail fast."""

    def test_cli_config_overrides_propagate_into_rendered_rule_commands(
        self,
        make_synthetic_workflow_inputs,
    ) -> None:
        inputs = make_synthetic_workflow_inputs([{"sample": "s_cfg", "bed": "bed_a"}])

        result = run_snakemake(
            [
                "--dry-run",
                "-p",
                "--config",
                f"sample_sheet={inputs['sheet']}",
                f"results_dir={inputs['results_dir']}",
                "mapping_min_mapq=23",
                "bamdash_export_svg=False",
            ]
        )

        assert result.returncode == 0, f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"
        combined = result.stdout + "\n" + result.stderr
        assert "-q 23" in combined
        assert "--no-svg" in combined

    @pytest.mark.parametrize(
        "bad_override",
        ["bwa_T=30", "mapping_min_mapq=-1"],
        ids=["legacy_key_bwa_T", "invalid_negative_mapq"],
    )
    def test_invalid_or_legacy_config_fails_before_dag_construction(
        self,
        make_synthetic_workflow_inputs,
        bad_override: str,
    ) -> None:
        inputs = make_synthetic_workflow_inputs([{"sample": "s_bad"}])

        result = run_snakemake(
            [
                "--dry-run",
                "--config",
                f"sample_sheet={inputs['sheet']}",
                f"results_dir={inputs['results_dir']}",
                bad_override,
            ]
        )

        assert result.returncode != 0
        assert "Error validating config file" in (result.stdout + result.stderr)
