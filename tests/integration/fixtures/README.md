# Test Fixtures

## `viral/`

Host-scrubbed, anonymized paired-end HSV-1 (UL23/UL30) amplicon sequencing dataset used for end-to-end pipeline testing (`tests/integration/test_pipeline_smoke.py`):

- `HSV_1_UL23_UL30.fasta` — HSV-1 UL23 (1,619 bp) and UL30 (4,150 bp) reference sequences
- `HSV_1_UL23_UL30.bed` — Matching amplicon primer BED coordinates
- `hsv1_test_R1.fastq.gz`, `hsv1_test_R2.fastq.gz` — 10,676 anonymized viral-only read pairs (~1.46 MB total)
- `expected/` — Expected final variant TSVs (`sample_{trimmed,untrimmed}_variants.tsv`) and consensus FASTAs (`sample_{trimmed,untrimmed}.consensus.fasta`) used to catch exact regressions in variant calling and consensus generation

## Generation Steps

Generated using `bwa` (0.7.19) and `samtools` (1.22) from `workflow/envs/aln.yaml`:

### 1. Copy and index the viral reference

```bash
mkdir -p tests/integration/fixtures/viral
tr -d '\r' < path/to/HSV_1_UL23_UL30.fasta | awk '1' > tests/integration/fixtures/viral/HSV_1_UL23_UL30.fasta
tr -d '\r' < path/to/HSV_1_UL23_UL30.bed | awk '1' > tests/integration/fixtures/viral/HSV_1_UL23_UL30.bed

bwa index tests/integration/fixtures/viral/HSV_1_UL23_UL30.fasta
```

### 2. Align to the viral reference, strip host/unmapped reads, subsample, and export paired FASTQ

```bash
bwa mem -t 8 tests/integration/fixtures/viral/HSV_1_UL23_UL30.fasta \
    path/to/raw_R1.fastq.gz \
    path/to/raw_R2.fastq.gz \
  | samtools view -b -f 3 -F 4 -F 256 -F 2048 -s 42.035 - \
  | samtools sort -n -@ 4 - \
  | samtools fastq -1 filtered_R1.fastq -2 filtered_R2.fastq -0 /dev/null -s /dev/null -n -
```

- `-f 3 -F 4 -F 256 -F 2048` retains only properly paired primary viral alignments (stripping all unmapped/host reads).
- `-s 42.035` reproducibly subsamples 3.5% of read pairs with seed `42`.

### 3. Anonymize FASTQ read headers and compress

```bash
awk 'NR%4==1 { printf "@read_%06d/1\n", int((NR-1)/4)+1; next } NR%4==3 { print "+"; next } { print }' \
    filtered_R1.fastq | gzip > tests/integration/fixtures/viral/hsv1_test_R1.fastq.gz

awk 'NR%4==1 { printf "@read_%06d/2\n", int((NR-1)/4)+1; next } NR%4==3 { print "+"; next } { print }' \
    filtered_R2.fastq | gzip > tests/integration/fixtures/viral/hsv1_test_R2.fastq.gz
```

### 4. Verify viral mapping

```bash
bwa mem -t 4 tests/integration/fixtures/viral/HSV_1_UL23_UL30.fasta \
    tests/integration/fixtures/viral/hsv1_test_R1.fastq.gz \
    tests/integration/fixtures/viral/hsv1_test_R2.fastq.gz \
  | samtools flagstat -
```
