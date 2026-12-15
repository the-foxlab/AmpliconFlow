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
        min_quality=config.get("cons_ivar_min_variant_quality", 30),
        min_freq=config.get("cons_ivar_min_consensus_frequency", 0.75),
        min_insertion_freq=config.get("cons_ivar_min_insertion_frequency", 0.75),
        min_depth=config.get("cons_ivar_min_depth", 20),
        prefix=lambda wildcards: ctx.res_path(
            f"{wildcards.sample}/consensus/{wildcards.sample}_{wildcards.reference}_consensus"
        ),
        mpileup_A="-A" if config.get("cons_mpileup_A", True) else "",
        mpileup_a="-a" if config.get("cons_mpileup_a", True) else "",
        mpileup_d=config.get("cons_mpileup_d", 0),
        mpileup_Q=config.get("cons_mpileup_Q", 0),
    threads: 1
    resources:
        mem_mb=4096,
    conda:
        "../envs/aln.yaml"
    shell:
        """
        samtools mpileup {params.mpileup_A} {params.mpileup_a} -d {params.mpileup_d} -Q {params.mpileup_Q} \
            {input.bam:q} 2> {log.stderr:q} | \
        ivar consensus -p {params.prefix:q} -q {params.min_quality} -t {params.min_freq} -c {params.min_insertion_freq} \
            -m {params.min_depth} -n N > {log.stdout:q} 2>> {log.stderr:q};
        """


rule merge_aln_and_cons_together:
    """Merge per-reference BAMs and concatenate per-reference consensus FASTAs into final per-sample outputs."""
    input:
        bam=ctx.get_all_bams_for_sample,
        bai=lambda wildcards: [f"{bam}.bai" for bam in ctx.get_all_bams_for_sample(wildcards)],
        fastas=lambda wildcards: [
            ctx.res_path(f"{wildcards.sample}/consensus/{wildcards.sample}_{reference}_consensus.fa")
            for reference in ctx.samples_map[wildcards.sample]["references"]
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
