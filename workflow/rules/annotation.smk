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
        min_depth=config["respro_min_depth"],
        min_allele_frequency=config["respro_min_allele_frequency"],
        export_json_flag="-e json" if config["respro_export_json"] else "",
        export_pdf_flag="-e pdf" if config["respro_export_pdf"] else "",
        export_tsv_flag="-e tsv" if config["respro_export_tsv"] else "",
    threads: 1
    resources:
        mem_mb=4096,
    conda:
        "../envs/respro.yaml"
    shell:
        """
        respro vcf --project {input.respro_db:q} --vcf {input.vcf:q} --ref-fasta {input.ref:q} \
            --sample {wildcards.sample:q} --bam {input.bam:q} \
            --min-depth {params.min_depth} --min-af {params.min_allele_frequency} \
            {params.export_json_flag} {params.export_pdf_flag} {params.export_tsv_flag} \
            --output {output.html:q} > {log.stdout:q} 2> {log.stderr:q};
        """
