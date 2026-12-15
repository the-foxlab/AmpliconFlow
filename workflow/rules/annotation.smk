# Variant annotation and antiviral resistance profiling rules.


rule profile_with_respro:
    """Profile called variants against an optional ResistanceProfiler database for antiviral resistance phenotyping."""
    input:
        bam=_append_res_dir("{sample}/{sample}.bam"),
        bai=_append_res_dir("{sample}/{sample}.bam.bai"),
        ref=_get_indexed_reference_fasta,
        vcf=_append_res_dir("{sample}/{sample}.vcf"),
        respro_db=_respro_db_file,
    output:
        html=_append_res_dir("{sample}/{sample}.respro.html"),
    log:
        stdout=_append_res_dir("logs/{sample}/profile_with_respro.stdout.log"),
        stderr=_append_res_dir("logs/{sample}/profile_with_respro.stderr.log"),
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
