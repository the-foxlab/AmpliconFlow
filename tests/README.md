# AmpliconFlow Test Suite

AmpliconFlow uses a pytest suite organized into unit, workflow, and integration tests for fast feedback during development and full end-to-end verification on real viral sequencing data:

| Suite | Directory | Scope | Requirements |
|---|---|---|---|
| **Unit** | `tests/unit/` | Python scripts and workflow helpers (`mask_refs.py`, `primers_to_amplicons.py`, `report_summary.py`, `snakefile_helpers.py`) | Python 3.11 + `requirements_pytest.txt` (no bioinformatics conda envs) |
| **Workflow** | `tests/workflow/` | Snakemake `--dry-run` DAG rule sets, multi-reference fan-out, reference deduplication, JSON Schema config validation, and `snakemake --lint` | Snakemake 9 base env (`workflow/envs/base.yaml`) + `pytest` |
| **Integration** | `tests/integration/` | End-to-end `snakemake --use-conda --notemp` test on the scrubbed HSV-1 dataset verifying presence of all final and intermediate files, exact variant/consensus stability, BAM primer trimming, low-coverage masking, and variant reflection in consensus | Snakemake 9 base env + `pytest` + `conda` (reuses `--conda-prefix`) |

---

## Running Tests

`pyproject.toml` configures `addopts = "-p tests.cli_options -m 'not integration'"`, so plain `pytest` runs only the fast unit and workflow checks by default.

```bash
# Unit tests only (Python scripts & helpers; no Snakemake or conda required)
pytest tests/unit/ -v

# Workflow tests only (Snakemake DAG, config schema, and lint checks; requires Snakemake base env)
pytest tests/workflow/ -v

# Unit + workflow tests combined (default selection)
pytest -v
pytest -m "not integration" -v

# End-to-end integration smoke test (reuses <repo>/.snakemake/conda by default)
pytest -m integration -v

# Integration smoke test with an explicit reusable conda cache directory
pytest -m integration --conda-prefix .snakemake/conda -v

# Integration smoke test offline (reusing an existing local HerpesDRG ResistanceProfiler database)
pytest -m integration --conda-prefix .snakemake/conda --respro-db /path/to/herpesdrg.db -v
```

### Pytest CLI Options

Registered via `tests/cli_options.py` (preloaded in `pyproject.toml`):

- `--conda-prefix <dir>`: Reusable conda environment cache directory forwarded to `snakemake --conda-prefix` during integration runs (default: `<repo>/.snakemake/conda`).
- `--respro-db <path>`: Optional path to an existing ResistanceProfiler `.db` file. When omitted, the integration smoke test builds a fresh HerpesDRG database into a temporary directory on the fly via `respro databases --download herpesdrg --no-additional-info -o <tmp_db>` inside the `workflow/envs/respro.yaml` conda environment (no `.db` binary is committed to git).

---

## Test Fixtures

See [`integration/fixtures/README.md`](integration/fixtures/README.md) for details on the host-scrubbed, anonymized viral test dataset under `tests/integration/fixtures/viral/` and how it was generated.

---

## Continuous Integration (`.github/workflows/tests.yml`)

| Job | Scope | Trigger Conditions | Conda / Cache Behavior |
|---|---|---|---|
| `unit-tests` | Unit (`tests/unit/`) | Every `pull_request` to `main`, `push` to `main`, `workflow_dispatch` | Python 3.11 with `pip install -r requirements_pytest.txt` |
| `workflow-tests` | Workflow (`tests/workflow/`) | Every `pull_request` to `main`, `push` to `main`, `workflow_dispatch` | `setup-miniconda` from `workflow/envs/base.yaml` + `pytest` |
| `integration-tests` | Integration (`tests/integration/`) | `workflow_dispatch`, `push` to `main`, and PRs labeled `run-integration` (never blocks normal PRs) | `setup-miniconda` from `workflow/envs/base.yaml` + `actions/cache` on `${{ github.workspace }}/.snakemake/conda` keyed on `hashFiles('workflow/envs/*.yaml')` |

---

## Checklist: Extending Tests for New Rules or Scripts

When adding a new Python script, configuration parameter, or Snakemake rule:

1. **New or modified Python script (`workflow/scripts/`):**
   - Add or extend a focused unit test module under `tests/unit/test_<script>.py`.
   - Test valid inputs, boundary values, malformed input rejection, and deterministic output without requiring bioinformatics tool conda environments.
2. **New or modified config key (`config/config.yaml` + `workflow/schemas/config.schema.yaml`):**
   - Keep `config/config.yaml` and `workflow/schemas/config.schema.yaml` in sync (`tests/workflow/test_workflow.py` verifies Snakemake schema wiring end-to-end; avoid duplicating `jsonschema` boundary matrices per field).
   - Verify CLI/config override propagation via `snakemake --dry-run -p` in `tests/workflow/test_workflow.py`.
3. **New or modified Snakemake rule (`workflow/rules/*.smk` + `workflow/Snakefile`):**
   - Verify rule scheduling across relevant sample-sheet and config branches (trimmed vs untrimmed, optional columns, toggles) in `tests/workflow/test_workflow.py`.
   - Confirm `snakemake --lint` still exits 0 via `tests/workflow/test_workflow.py`.
   - Add presence and **semantic content assertions** (never brittle byte-diffs or raw file hashes) for the new output artifact in `tests/integration/test_pipeline_smoke.py`.
4. **Before opening a PR:**
   - Run `pytest -m "not integration" -v` locally.
   - If rules, conda envs, or outputs changed, also run `pytest -m integration --conda-prefix .snakemake/conda -v` locally or apply the `run-integration` label to your PR.
