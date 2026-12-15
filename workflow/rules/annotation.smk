# Variant annotation and antiviral resistance profiling rules.


rule profile_with_respro:
    """Profile called variants against an optional ResistanceProfiler database for antiviral resistance phenotyping."""
    input:
        bam=ctx.res_path("{sample}/{sample}.bam"),
        bai=ctx.res_path("{sample}/{sample}.bam.bai"),
        ref=ctx.get_indexed_reference_fasta,
        vcf=ctx.res_path("{sample}/{sample}.vcf"),
        respro_db=ctx.get_respro_db,
    output:
        html=ctx.res_path("{sample}/{sample}.respro.html"),
    log:
        stdout=ctx.res_path("logs/{sample}/profile_with_respro.stdout.log"),
        stderr=ctx.res_path("logs/{sample}/profile_with_respro.stderr.log"),
    params:
        depth=config.get("respro_min_depth", 10),
        af=config.get("respro_min_af", 0.01),
        json="-e json" if config.get("respro_export_json", True) else "",
        pdf="-e pdf" if config.get("respro_export_pdf", True) else "",
        tsv="-e tsv" if config.get("respro_export_tsv", True) else "",
    threads: 1
    resources:
        mem_mb=4096,
    conda:
        "../envs/respro.yaml"
    shell:
        """
        respro vcf --project {input.respro_db:q} --vcf {input.vcf:q} --ref-fasta {input.ref:q} \
            --sample {wildcards.sample:q} --bam {input.bam:q} \
            --min-depth {params.depth} --min-af {params.af} {params.json} {params.pdf} {params.tsv} \
            --output {output.html:q} > {log.stdout:q} 2> {log.stderr:q};
        """
