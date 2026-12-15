"""Snakemake lint and JSON Schema configuration validation tests."""

from __future__ import annotations

from pathlib import Path

import pytest

from tests.workflow.conftest import requires_snakemake, run_snakemake


@requires_snakemake
class TestWorkflowLint:
    """Verify Snakemake's built-in linter passes cleanly on workflow/Snakefile."""

    def test_snakemake_lint_exits_zero(self, make_synthetic_workflow_inputs) -> None:
        inputs = make_synthetic_workflow_inputs(
            [
                {"sample": "s_trimmed", "bed": "bed_a", "respro_db": "respro_db"},
                {"sample": "s_untrimmed"},
            ]
        )

        result = run_snakemake(
            [
                "--lint",
                "--config",
                f"sample_sheet={inputs['sheet']}",
                f"results_dir={inputs['results_dir']}",
            ]
        )

        assert result.returncode == 0, f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"


@requires_snakemake
class TestConfigSchemaValidation:
    """Verify workflow/schemas/config.schema.yaml defaults, bounds, enums, and strict key checking."""

    def test_minimal_configfile_populates_schema_defaults(
        self,
        tmp_path: Path,
        make_synthetic_workflow_inputs,
    ) -> None:
        inputs = make_synthetic_workflow_inputs([{"sample": "s_min"}])
        minimal_cfg = tmp_path / "minimal_config.yaml"
        minimal_cfg.write_text(
            f"sample_sheet: {inputs['sheet']}\nresults_dir: {inputs['results_dir']}\n",
            encoding="utf-8",
        )

        result = run_snakemake(["--dry-run", "--configfile", str(minimal_cfg)])

        assert result.returncode == 0, f"stdout:\n{result.stdout}\nstderr:\n{result.stderr}"

    @pytest.mark.parametrize(
        "override",
        [
            "bwa_T=30",
            "res_dir=custom_out",
            "samtools_filtering_post_mapping_q=15",
            "cons_mpileup_d=0",
            "lofreq_filter_v=20",
            "bamdash_bs=10",
            "unknown_config_key=123",
        ],
        ids=[
            "legacy_bwa_T",
            "legacy_res_dir",
            "legacy_samtools_q",
            "legacy_cons_mpileup_d",
            "legacy_lofreq_v",
            "legacy_bamdash_bs",
            "unknown_key",
        ],
    )
    def test_rejects_legacy_and_unknown_config_keys(
        self,
        make_synthetic_workflow_inputs,
        override: str,
    ) -> None:
        inputs = make_synthetic_workflow_inputs([{"sample": "s_schema"}])

        result = run_snakemake(
            [
                "--dry-run",
                "--config",
                f"sample_sheet={inputs['sheet']}",
                f"results_dir={inputs['results_dir']}",
                override,
            ]
        )

        assert result.returncode != 0
        assert "Error validating config file" in (result.stdout + result.stderr)

    @pytest.mark.parametrize(
        "override",
        [
            "mapping_min_mapq=-1",
            "mapping_min_mapq=256",
            "consensus_min_allele_frequency=1.5",
            "bcftools_norm_sort_mode=invalid",
            "bcftools_norm_ref_mismatch_action=z",
            "fastp_min_read_length=0",
            "bamdash_bin_size=0",
        ],
        ids=[
            "negative_mapq",
            "mapq_above_255",
            "af_above_1",
            "invalid_sort_mode",
            "invalid_check_ref",
            "zero_read_length",
            "zero_bin_size",
        ],
    )
    def test_rejects_out_of_bounds_and_invalid_enum_values(
        self,
        make_synthetic_workflow_inputs,
        override: str,
    ) -> None:
        inputs = make_synthetic_workflow_inputs([{"sample": "s_bounds"}])

        result = run_snakemake(
            [
                "--dry-run",
                "--config",
                f"sample_sheet={inputs['sheet']}",
                f"results_dir={inputs['results_dir']}",
                override,
            ]
        )

        assert result.returncode != 0
        assert "Error validating config file" in (result.stdout + result.stderr)
