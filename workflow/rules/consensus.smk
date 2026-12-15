# Consensus sequence generation and per-sample alignment/consensus merging rules.


rule create_consensus:
    """Generate a per-reference consensus FASTA using samtools mpileup piped into iVar consensus."""
    input:
        bam=ctx.get_bam_input,
    output:
        fasta=temp(ctx.res_path("{sample}/consensus/{sample}_{reference}_consensus.fa")),
        qual=temp(ctx.res_path("{sample}/consensus/{sample}_{reference}_consensus.qual.txt")),
    log:
        stdout=ctx.res_path("logs/{sample}/create_consensus_{reference}.stdout.log"),
        stderr=ctx.res_path("logs/{sample}/create_consensus_{reference}.stderr.log"),
    params:
        include_anomalous_pairs_flag="-A" if config["consensus_include_anomalous_pairs"] else "",
        output_zero_depth_flag="-a" if config["consensus_output_zero_depth_positions"] else "",
        max_pileup_depth=config["consensus_max_pileup_depth"],
        mpileup_min_base_quality=config["consensus_mpileup_min_base_quality"],
        min_base_quality=config["consensus_min_base_quality"],
        min_allele_frequency=config["consensus_min_allele_frequency"],
        min_insertion_frequency=config["consensus_min_insertion_frequency"],
        min_depth=config["consensus_min_depth"],
        output_prefix=lambda wildcards: ctx.res_path(
            f"{wildcards.sample}/consensus/{wildcards.sample}_{wildcards.reference}_consensus"
        ),
    threads: 1
    resources:
        mem_mb=4096,
    conda:
        "../envs/aln.yaml"
    shell:
        """
        samtools mpileup {params.include_anomalous_pairs_flag} {params.output_zero_depth_flag} \
            -d {params.max_pileup_depth} -Q {params.mpileup_min_base_quality} \
            {input.bam:q} 2> {log.stderr:q} | \
        ivar consensus -p {params.output_prefix:q} -q {params.min_base_quality} \
            -t {params.min_allele_frequency} -c {params.min_insertion_frequency} \
            -m {params.min_depth} -n N > {log.stdout:q} 2>> {log.stderr:q};
        """


rule merge_aln_and_cons_together:
    """Merge per-reference BAMs and concatenate per-reference consensus FASTAs into final per-sample outputs."""
    input:
        unpack(ctx.get_all_bams_for_sample),
        fastas=lambda wildcards: [
            ctx.res_path(f"{wildcards.sample}/consensus/{wildcards.sample}_{reference}_consensus.fa")
            for reference in ctx.samples_map[wildcards.sample].references
        ],
    output:
        merged_bam=ctx.res_path("{sample}/{sample}.bam"),
        merged_bai=ctx.res_path("{sample}/{sample}.bam.bai"),
        merged_fasta=ctx.res_path("{sample}/{sample}.consensus.fasta"),
    log:
        stdout=ctx.res_path("logs/{sample}/merge_aln_and_cons_together.stdout.log"),
        stderr=ctx.res_path("logs/{sample}/merge_aln_and_cons_together.stderr.log"),
    threads: 1
    resources:
        mem_mb=2048,
    conda:
        "../envs/aln.yaml"
    shell:
        """
        samtools merge -o {output.merged_bam:q} {input.bam:q} > {log.stdout:q} 2> {log.stderr:q};
        samtools index {output.merged_bam:q} >> {log.stdout:q} 2>> {log.stderr:q};
        cat {input.fastas:q} > {output.merged_fasta:q} 2>> {log.stderr:q};
        """
