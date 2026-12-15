# Consensus sequence generation and per-sample alignment/consensus merging rules.


rule create_consensus:
    """Generate a per-reference consensus FASTA using samtools mpileup piped into iVar consensus."""
    input:
        bam=get_bam_input,
    output:
        fasta=temp(_append_res_dir("{sample}/consensus/{sample}_{reference}_consensus.fa")),
        qual=temp(_append_res_dir("{sample}/consensus/{sample}_{reference}_consensus.qual.txt")),
    log:
        stdout=_append_res_dir("logs/{sample}/create_consensus_{reference}.stdout.log"),
        stderr=_append_res_dir("logs/{sample}/create_consensus_{reference}.stderr.log"),
    params:
        min_quality=config.get("cons_ivar_min_variant_quality", 30),
        min_freq=config.get("cons_ivar_min_consensus_frequency", 0.75),
        min_insertion_freq=config.get("cons_ivar_min_insertion_frequency", 0.75),
        min_depth=config.get("cons_ivar_min_depth", 20),
        prefix=lambda wildcards: _append_res_dir(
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
        bam=get_all_bams_per_sample,
        bai=lambda wildcards: [f"{bam}.bai" for bam in get_all_bams_per_sample(wildcards)],
        fastas=lambda wildcards: [
            _append_res_dir(f"{wildcards.sample}/consensus/{wildcards.sample}_{reference}_consensus.fa")
            for reference in SAMPLES_MAP[wildcards.sample]["references"]
        ],
    output:
        merged_bam=_append_res_dir("{sample}/{sample}.bam"),
        merged_bai=_append_res_dir("{sample}/{sample}.bam.bai"),
        merged_fasta=_append_res_dir("{sample}/{sample}.consensus.fasta"),
    log:
        stdout=_append_res_dir("logs/{sample}/merge_aln_and_cons_together.stdout.log"),
        stderr=_append_res_dir("logs/{sample}/merge_aln_and_cons_together.stderr.log"),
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
