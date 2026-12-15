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
        include_anomalous_pairs_flag="-A" if config["ivar_variants_include_anomalous_pairs"] else "",
        max_pileup_depth=config["ivar_variants_max_pileup_depth"],
        disable_baq_flag="-B" if config["ivar_variants_disable_baq"] else "",
        mpileup_min_base_quality=config["ivar_variants_mpileup_min_base_quality"],
        output_prefix=lambda wildcards: ctx.res_path(
            f"{wildcards.sample}/variants/{wildcards.sample}_{wildcards.reference}.ivar"
        ),
        min_base_quality=config["ivar_variants_min_base_quality"],
        min_allele_frequency=config["ivar_variants_min_allele_frequency"],
        reference_name=lambda wildcards: wildcards.reference,
    threads: 1
    resources:
        mem_mb=4096,
    conda:
        "../envs/aln.yaml"
    shell:
        """
        samtools faidx {input.ref:q} {params.reference_name:q} > {output.temp_fasta:q} 2> {log.stderr:q};
        samtools mpileup {params.include_anomalous_pairs_flag} -d {params.max_pileup_depth} \
            {params.disable_baq_flag} -Q {params.mpileup_min_base_quality} \
            --reference {output.temp_fasta:q} {input.bam:q} 2>> {log.stderr:q} | \
        ivar variants -p {params.output_prefix:q} -q {params.min_base_quality} \
            -t {params.min_allele_frequency} -r {input.ref:q} \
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
        disable_lofreq_defaults_flag="--no-defaults" if config["variant_filter_disable_lofreq_defaults"] else "",
        min_depth=config["variant_filter_min_depth"],
        max_depth=config["variant_filter_max_depth"],
        min_allele_frequency=config["variant_filter_min_allele_frequency"],
        max_allele_frequency=config["variant_filter_max_allele_frequency"],
    threads: 1
    resources:
        mem_mb=2048,
    conda:
        "../envs/lofreq.yaml"
    shell:
        """
        lofreq filter -i {input.vcf:q} {params.disable_lofreq_defaults_flag} --verbose \
            -v {params.min_depth} -V {params.max_depth} \
            -a {params.min_allele_frequency} -A {params.max_allele_frequency} \
            -o {output.vcf:q} > {log.stdout:q} 2> {log.stderr:q};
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
        ref_mismatch_action=config["bcftools_norm_ref_mismatch_action"],
        site_window=config["bcftools_norm_site_window"],
        sort_mode=config["bcftools_norm_sort_mode"],
    threads: 4
    resources:
        mem_mb=4096,
    conda:
        "../envs/bcftools.yaml"
    shell:
        """
        bgzip -c {input.vcf:q} > {output.input_gz:q} 2> {log.stderr:q};
        bcftools index {output.input_gz:q} > {log.stdout:q} 2>> {log.stderr:q};
        bcftools norm --fasta-ref {input.ref:q} --check-ref {params.ref_mismatch_action:q} \
            --site-win {params.site_window} --sort {params.sort_mode:q} --output-type z \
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
        extract_fields=config["snpsift_extract_fields"],
    threads: 1
    resources:
        mem_mb=2048,
    conda:
        "../envs/snpsift.yaml"
    shell:
        """
        SnpSift extractFields {input.vcf:q} {params.extract_fields:q} > {output.tsv:q} 2> {log.stderr:q};
        """
