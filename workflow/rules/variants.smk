# Variant calling, VCF conversion, filtering, normalization, merging, and field extraction rules.


rule call_variants_ivar:
    """Call per-reference variants with samtools mpileup and iVar variants."""
    input:
        bam=ctx.get_bam_input,
        ref=ctx.get_indexed_reference_fasta,
        ref_index=ctx.get_indexed_reference_fasta_index,
    output:
        temp_fasta=temp(ctx.res_path("{sample}/variants/{sample}_{reference}_temp_ref_file.fasta")),
        temp_fai=temp(ctx.res_path("{sample}/variants/{sample}_{reference}_temp_ref_file.fasta.fai")),
        tsv=temp(ctx.res_path("{sample}/variants/{sample}_{reference}.ivar.tsv")),
    log:
        stdout=ctx.res_path("logs/{sample}/call_variants_ivar_{reference}.stdout.log"),
        stderr=ctx.res_path("logs/{sample}/call_variants_ivar_{reference}.stderr.log"),
    params:
        mpileup_A="-A" if config.get("ivar_variant_mpileup_A", True) else "",
        mpileup_d=config.get("ivar_variant_mpileup_d", 0),
        mpileup_B="-B" if config.get("ivar_variant_mpileup_B", True) else "",
        mpileup_Q=config.get("ivar_variant_mpileup_Q", 0),
        ivar_prefix=lambda wildcards: ctx.res_path(
            f"{wildcards.sample}/variants/{wildcards.sample}_{wildcards.reference}.ivar"
        ),
        ivar_q=config.get("ivar_variant_min_variant_quality", 30),
        ivar_t=config.get("ivar_variant_t", 0.0),
        ref_name=lambda wildcards: wildcards.reference,
    threads: 1
    resources:
        mem_mb=4096,
    conda:
        "../envs/aln.yaml"
    shell:
        """
        samtools faidx {input.ref:q} {params.ref_name:q} > {output.temp_fasta:q} 2> {log.stderr:q};
        samtools mpileup {params.mpileup_A} -d {params.mpileup_d} {params.mpileup_B} -Q {params.mpileup_Q} \
            --reference {output.temp_fasta:q} {input.bam:q} 2>> {log.stderr:q} | \
        ivar variants -p {params.ivar_prefix:q} -q {params.ivar_q} -t {params.ivar_t} -r {input.ref:q} \
            > {log.stdout:q} 2>> {log.stderr:q};
        """


rule transform_ivar_to_vcf:
    """Convert an iVar TSV variant table into VCFv4.2 format."""
    input:
        ivar_tsv=ctx.res_path("{sample}/variants/{sample}_{reference}.ivar.tsv"),
        script=workflow.source_path("../scripts/ivar_variants_to_vcf.py"),
    output:
        vcf=temp(ctx.res_path("{sample}/variants/{sample}_{reference}.ivar.vcf")),
    log:
        stdout=ctx.res_path("logs/{sample}/transform_ivar_to_vcf_{reference}.stdout.log"),
        stderr=ctx.res_path("logs/{sample}/transform_ivar_to_vcf_{reference}.stderr.log"),
    threads: 1
    resources:
        mem_mb=1024,
    conda:
        "../envs/var_to_vcf.yaml"
    shell:
        """
        python {input.script:q} {input.ivar_tsv:q} {output.vcf:q} > {log.stdout:q} 2> {log.stderr:q};
        """


rule filter_variants_lofreq:
    """Filter per-reference VCF variants by depth and allele frequency using lofreq filter."""
    input:
        vcf=ctx.res_path("{sample}/variants/{sample}_{reference}.ivar.vcf"),
    output:
        vcf=temp(ctx.res_path("{sample}/variants/{sample}_{reference}.ivar.lofreq_filtered.vcf")),
    log:
        stdout=ctx.res_path("logs/{sample}/filter_variants_lofreq_{reference}.stdout.log"),
        stderr=ctx.res_path("logs/{sample}/filter_variants_lofreq_{reference}.stderr.log"),
    params:
        lofreq_no_defaults="--no-defaults " if config.get("lofreq_filter_no_defaults", True) else "",
        lofreq_v=config.get("lofreq_filter_v", 20),
        lofreq_V=config.get("lofreq_filter_V", 0),
        lofreq_a=config.get("lofreq_filter_a", 0.1),
        lofreq_A=config.get("lofreq_filter_A", 0.0),
    threads: 1
    resources:
        mem_mb=2048,
    conda:
        "../envs/lofreq.yaml"
    shell:
        """
        lofreq filter -i {input.vcf:q} {params.lofreq_no_defaults} --verbose -v {params.lofreq_v} -V {params.lofreq_V} \
            -a {params.lofreq_a} -A {params.lofreq_A} -o {output.vcf:q} > {log.stdout:q} 2> {log.stderr:q};
        """


rule bcftools_normalize_variants:
    """Compress, index, and left-align/normalize per-reference VCF variants with bcftools norm."""
    input:
        vcf=ctx.res_path("{sample}/variants/{sample}_{reference}.ivar.lofreq_filtered.vcf"),
        ref=ctx.get_indexed_reference_fasta,
        ref_index=ctx.get_indexed_reference_fasta_index,
    output:
        vcf=temp(ctx.res_path("{sample}/variants/{sample}_{reference}.ivar.lofreq_filtered.normalized.vcf.gz")),
        tbi=temp(ctx.res_path("{sample}/variants/{sample}_{reference}.ivar.lofreq_filtered.normalized.vcf.gz.tbi")),
        input_gz=temp(ctx.res_path("{sample}/variants/{sample}_{reference}.ivar.lofreq_filtered.vcf.gz")),
        input_csi=temp(ctx.res_path("{sample}/variants/{sample}_{reference}.ivar.lofreq_filtered.vcf.gz.csi")),
    log:
        stdout=ctx.res_path("logs/{sample}/bcftools_normalize_variants_{reference}.stdout.log"),
        stderr=ctx.res_path("logs/{sample}/bcftools_normalize_variants_{reference}.stderr.log"),
    params:
        check_ref=config.get("bcftools_normalize_check_ref", "w"),
        site_win=config.get("bcftools_normalize_site_win", 1000),
        sort=config.get("bcftools_normalize_sort", "pos"),
    threads: 4
    resources:
        mem_mb=4096,
    conda:
        "../envs/bcftools.yaml"
    shell:
        """
        bgzip -c {input.vcf:q} > {output.input_gz:q} 2> {log.stderr:q};
        bcftools index {output.input_gz:q} > {log.stdout:q} 2>> {log.stderr:q};
        bcftools norm --fasta-ref {input.ref:q} --check-ref {params.check_ref} --site-win {params.site_win} \
            --sort {params.sort} --output-type z \
            --threads {threads} -o {output.vcf:q} {output.input_gz:q} >> {log.stdout:q} 2>> {log.stderr:q};
        bcftools index -t {output.vcf:q} >> {log.stdout:q} 2>> {log.stderr:q};
        """


rule merge_vcfs_together:
    """Concatenate normalized per-reference VCFs into a single per-sample VCF."""
    input:
        vcfs=lambda wildcards: [
            ctx.res_path(
                f"{wildcards.sample}/variants/{wildcards.sample}_{reference}.ivar.lofreq_filtered.normalized.vcf.gz"
            )
            for reference in ctx.samples_map[wildcards.sample].references
        ],
        tbis=lambda wildcards: [
            ctx.res_path(
                f"{wildcards.sample}/variants/{wildcards.sample}_{reference}.ivar.lofreq_filtered.normalized.vcf.gz.tbi"
            )
            for reference in ctx.samples_map[wildcards.sample].references
        ],
    output:
        merged_vcfs=ctx.res_path("{sample}/{sample}.vcf"),
    log:
        stdout=ctx.res_path("logs/{sample}/merge_vcfs_together.stdout.log"),
        stderr=ctx.res_path("logs/{sample}/merge_vcfs_together.stderr.log"),
    threads: 1
    resources:
        mem_mb=2048,
    conda:
        "../envs/bcftools.yaml"
    shell:
        """
        bcftools concat --output-type v -o {output.merged_vcfs:q} {input.vcfs:q} > {log.stdout:q} 2> {log.stderr:q};
        """


rule snpsift_extract_fields:
    """Extract configured VCF fields into a tab-separated per-sample variant table using SnpSift."""
    input:
        vcf=ctx.res_path("{sample}/{sample}.vcf"),
    output:
        tsv=ctx.res_path("{sample}/{sample}_variants.tsv"),
    log:
        stderr=ctx.res_path("logs/{sample}/snpsift_extract_fields.stderr.log"),
    params:
        fields=config.get(
            "snpsift_extract_fields",
            ["CHROM", "POS", "REF", "ALT", "FILTER", "DP", "AF"],
        ),
    threads: 1
    resources:
        mem_mb=2048,
    conda:
        "../envs/snpsift.yaml"
    shell:
        """
        SnpSift extractFields {input.vcf:q} {params.fields:q} > {output.tsv:q} 2> {log.stderr:q};
        """
