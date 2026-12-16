# AmpliconFlow

> **Note:** This repository is under active development.

AmpliconFlow is a [Snakemake](https://snakemake.readthedocs.io/) 9 workflow for generating **consensus genomes** and **variant call files (VCF)** from amplicon-based (and untrimmed/WGS) viral NGS data.

### Key Inputs & Outputs

* **Inputs:** A sample sheet containing paths to raw NGS sequencing data and reference files for read mapping.
* **Outputs:**
  * Read alignments (`.bam` and `.bam.bai`)
  * Consensus genomes (`.consensus.fasta`)
  * Called variants (`.vcf` and `_variants.tsv`)
  * Interactive alignment visualizations via [BAMdash](https://github.com/jonas-fuchs/BAMdash) (`_plot.html`)
  * An aggregate HTML report with sample/reference coverage, variants, and amplicon recovery (`report_summary.html`)
  * Optional resistance genotyping with ResistanceProfiler (`.respro.html`)

## Workflow layout

The repository follows the standard Snakemake 9 directory structure:

```text
config/
  config.yaml                 # Workflow parameters and sample sheet path
workflow/
  Snakefile                   # Entrypoint, helper bindings, wildcard constraints, rule all, includes
  rules/
    reference.smk             # Reference masking, staging, and indexing
    qc.smk                    # Read QC and adapter/quality trimming
    mapping.smk               # Read mapping, per-reference BAM splitting, primer trimming
    consensus.smk             # Consensus calling and per-sample BAM/FASTA merging
    variants.smk              # Variant calling, VCF conversion, filtering, normalization, TSV export
    annotation.smk            # Optional ResistanceProfiler phenotyping
    reporting.smk             # Amplicon BED conversion, BAMdash visualization, run summary report
  scripts/                    # Pipeline helper and CLI scripts (+ Jinja2 report templates)
  schemas/
    config.schema.yaml        # JSON Schema (Draft 2020-12) validating all config parameters
  envs/                       # Per-rule Conda environment definitions (conda-forge/bioconda/nodefaults)
tests/                        # Test suite: unit/, workflow/ (DAG/schema/lint), integration/ + viral fixture
```

## Current pipeline behavior

The active workflow performs these steps (from preprocessing through variant analysis to final report generation):

| Step | Rule | Module | Main tools / scripts |
|---|---|---|---|
| Parse sample sheet, FASTA headers, optional BED targets | Helpers loaded in `workflow/Snakefile` | `workflow/scripts/snakefile_helpers.py` | Python stdlib, Biopython |
| Create masked reference if BED is present | `mask_reference` | `workflow/rules/reference.smk` | `workflow/scripts/mask_refs.py` |
| Copy unmasked reference if no BED is present | `copy_reference` | `workflow/rules/reference.smk` | coreutils |
| Build BWA/SAMtools indices | `prepare_reference` | `workflow/rules/reference.smk` | bwa, samtools |
| QC + adapter/quality trimming | `qc_trim` | `workflow/rules/qc.smk` | fastp |
| Map reads and create filtered BAM | `map_reads` | `workflow/rules/mapping.smk` | bwa mem, samtools |
| Split BAM by reference ID | `split_bam_by_reference` | `workflow/rules/mapping.smk` | samtools |
| Primer trimming on split BAM (only when BED is provided) | `trim_bam` | `workflow/rules/mapping.smk` | ivar, samtools |
| Build consensus sequence per reference | `create_consensus` | `workflow/rules/consensus.smk` | samtools, ivar |
| Merge per-reference BAMs and consensus FASTAs | `merge_aln_and_cons_together` | `workflow/rules/consensus.smk` | samtools |
| Call variants per reference | `call_variants_ivar` | `workflow/rules/variants.smk` | samtools, ivar |
| Convert iVar TSV to VCF | `transform_ivar_to_vcf` | `workflow/rules/variants.smk` | `workflow/scripts/ivar_variants_to_vcf.py` |
| Filter variants | `filter_variants_lofreq` | `workflow/rules/variants.smk` | lofreq |
| Normalize variants | `bcftools_normalize_variants` | `workflow/rules/variants.smk` | bcftools, bgzip |
| Merge per-reference VCFs | `merge_vcfs_together` | `workflow/rules/variants.smk` | bcftools |
| Extract tabular variant fields | `snpsift_extract_fields` | `workflow/rules/variants.smk` | SnpSift |
| Genotype results for antiviral resistance (optional) | `profile_with_respro` | `workflow/rules/annotation.smk` | respro |
| Derive amplicon BED from primer pairs (optional) | `primers_to_amplicons` | `workflow/rules/reporting.smk` | `workflow/scripts/primers_to_amplicons.py` |
| Generate BAM visualization HTML | `visualize_bam_bamdash` | `workflow/rules/reporting.smk` | bamdash |
| Aggregate run summary HTML report | `create_run_report` | `workflow/rules/reporting.smk` | `workflow/scripts/report_summary.py` |


## Sample sheet

Required columns:

| Column | Meaning |
|---|---|
| `sample` | Sample identifier (must be unique) |
| `reference_fasta` | Path to FASTA file |
| `r1` | Path to read 1 FASTQ(.gz) |
| `r2` | Path to read 2 FASTQ(.gz) |

Optional columns:

| Column | Meaning |
|---|---|
| `bed` | Primer BED file; enables masking + `trim_bam` branch |
| `respro_db` | ResistanceProfiler database used for antiviral resistance phenotyping |

Validation performed by the workflow:

1. Duplicate sample names are rejected
2. FASTA record IDs must be unique and non-empty
3. If BED is present, BED reference names must be a subset of FASTA IDs
4. Effective references per sample are BED reference names (if BED exists) or FASTA record IDs

See `example_sample_sheet.csv` for a template. Example format (dummy paths):

| sample | reference_fasta | respro_db | bed | r1 | r2 |
|---|---|---|---|---|---|
| sample_trimmed | /data/refs/hsv2_multi.fasta | /data/respro/database.db | /data/beds/hsv2_primers.bed | /data/fastqs/sample_R1.fastq.gz | /data/fastqs/sample_R2.fastq.gz |
| sample_untrimmed | /data/refs/hsv2_multi.fasta | /data/respro/database.db | | /data/fastqs/sample_R1.fastq.gz | /data/fastqs/sample_R2.fastq.gz |

## Output layout

All workflow outputs and rule logs are written under `results_dir` from `config/config.yaml`:

```text
<results_dir>/
  report_summary.html
  logs/
    copy_reference/
    mask_reference/
    prepare_reference/
    create_run_report.{stdout,stderr}.log
    <sample>/
      *.{stdout,stderr}.log
  references/
    <ref_id>/
      <ref_id>.masked.fasta or <ref_id>.unmasked.fasta
      *.fai *.amb *.ann *.bwt *.pac *.sa
  <sample>/
    <sample>.bam
    <sample>.bam.bai
    <sample>.consensus.fasta
    <sample>.vcf
    <sample>_variants.tsv
    <sample>_plot.html
    <sample>.fastp.html
    <sample>.respro.html        # when respro_db is configured
    qc/                         # temporary intermediates
    mapping/                    # temporary intermediates
    consensus/                  # temporary intermediates
    variants/                   # temporary intermediates
```

All rule logs are self-contained under `<results_dir>/logs/`.

## Configuration

All workflow parameters use a flat, self-explanatory `snake_case` convention (`<stage_or_tool>_<parameter_name>`) defined in [`config/config.yaml`](config/config.yaml) and validated at workflow startup against [`workflow/schemas/config.schema.yaml`](workflow/schemas/config.schema.yaml) (JSON Schema Draft 2020-12):

- **Strict validation:** `additionalProperties: false` ensures typos or unknown keys fail fast before any job is scheduled.
- **Type & range checks:** Numeric thresholds (e.g., `mapping_min_mapq`, integer SAM bitmasks `mapping_required_sam_flags`/`mapping_excluded_sam_flags`, allele frequencies in `[0.0, 1.0]`) and enums (`bcftools_norm_ref_mismatch_action`, `bcftools_norm_sort_mode`) are enforced automatically.
- **Defaults:** Supplying a minimal `--configfile` containing only `sample_sheet` populates all remaining parameters from `workflow/schemas/config.schema.yaml`.
- **Overrides:** Override individual values on the CLI with `--config key=value` (for example `--config results_dir=out mapping_min_mapq=20`) or pass an alternate YAML via `--configfile path/to/my_config.yaml`.
- **Post-mapping filtering (`samtools view`):**
  - `mapping_required_sam_flags` (`-f`, default `3`): `3` = paired & properly paired (default), `1` = paired (includes discordant pairs), `0` = no required flags.
  - `mapping_excluded_sam_flags` (`-F`, default `2308`): `2308` (`4 + 256 + 2048`) = unmapped, secondary, and supplementary/chimeric alignments excluded (primary mapped alignments only, default); `2052` (`4 + 2048`) = unmapped + supplementary; `260` (`4 + 256`) = unmapped + secondary (retains supplementary); `4` = unmapped only; `3844` (`2308 + 512 + 1024`) = also excludes QC-fail and PCR/optical duplicates.
  - `mapping_min_mapq` (`-q`, default `15`): BWA MEM emits all alignments down to `MAPQ=0` and `samtools view -q` performs MAPQ filtering. Lower to `0` when mapping against unmasked duplicated viral regions (e.g., inverted/terminal repeats where multi-mappers get `MAPQ=0`); where possible, `N`-masking one repeat copy in the reference FASTA is preferred so `mapping_min_mapq: 15` can stay enabled.

## Running the workflow

Make sure that Snakemake and the base dependencies specified in `workflow/envs/base.yaml` are installed before running the pipeline.

```bash
# Create Snakemake base environment
conda env create --name ampliconflow_base --file workflow/envs/base.yaml

# Activate environment
conda activate ampliconflow_base

# Lint workflow
snakemake --snakefile workflow/Snakefile --lint --config sample_sheet=path/to/samples.csv

# Dry run
snakemake --snakefile workflow/Snakefile -n -p --config sample_sheet=path/to/samples.csv

# Typical run (on internal infra)
snakemake --snakefile workflow/Snakefile --cores 60 --use-conda --verbose --conda-frontend conda

# Keeping all temporary files (useful for debugging)
snakemake --snakefile workflow/Snakefile --cores 60 --use-conda --verbose --conda-frontend conda --notemp
```

## Testing

AmpliconFlow ships with a pytest suite covering Python script unit tests, Snakemake DAG/schema/lint workflow tests, and an end-to-end integration smoke test on a host-scrubbed HSV-1 UL23/UL30 fixture. See [`tests/README.md`](tests/README.md) for full details, fixture scrubbing provenance, CI triggers, and the test-extension checklist.

```bash
# Unit + workflow fast checks (default; excludes integration tests)
pytest -v

# Unit tests only (scripts & helpers; no Snakemake or conda required)
pytest tests/unit/ -v

# Workflow tests only (Snakemake DAG, config schema, and lint checks)
pytest tests/workflow/ -v

# End-to-end integration smoke test (reuses .snakemake/conda by default)
pytest -m integration --conda-prefix .snakemake/conda -v
```

## DAG

Generate and render the DAG:

```bash
snakemake --snakefile workflow/Snakefile --dag | dot -Tsvg > dag.svg
```

The current `dag.svg` corresponds to an example run where one dataset is represented twice in the sample sheet (trimmed and untrimmed branch) and mapped against two HSV2 reference IDs (UL23 and UL30), demonstrating reference fan-out, conditional primer trimming, and the visualization branch that produces BAMdash HTML reports.

![Workflow DAG](dag.svg)


## Deduplicating references and primer BED files

A single run can use several reference databases for mapping.
In practice, many samples usually refer to the same reference for mapping, so rebuilding indexes for every sample would be inefficient.

To avoid this, the workflow derives a short, readable reference ID (`<fasta_stem>_<8-char-path-hash>`) from the resolved input paths so each unique combination is staged and indexed once:

- If no BED file is provided, the ID is derived from the resolved FASTA path only.
- If a BED file is provided, the ID is derived from the resolved FASTA + BED paths together.

Including the BED file is important because primer masking changes the effective reference used for mapping.
So the same FASTA with a different BED produces a different reference ID and a separate staged reference.

During sample-sheet loading, `WorkflowContext` maps each unique `ref_id` to its `(reference_fasta, bed)` pair and reuses the corresponding staged reference and BWA/samtools index files across all samples sharing that ID.
