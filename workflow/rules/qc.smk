# Read quality control and adapter/quality trimming rules.


rule qc_trim:
    """Run fastp adapter/quality trimming and generate per-sample QC HTML and JSON reports."""
    input:
        r1=lambda wildcards: ctx.samples_map[wildcards.sample].r1,
        r2=lambda wildcards: ctx.samples_map[wildcards.sample].r2,
    output:
        r1=temp(ctx.res_path("{sample}/qc/{sample}_R1.fastq.gz")),
        r2=temp(ctx.res_path("{sample}/qc/{sample}_R2.fastq.gz")),
        html=ctx.res_path("{sample}/{sample}.fastp.html"),
        json=temp(ctx.res_path("{sample}/qc/{sample}.json")),
    log:
        stdout=ctx.res_path("logs/{sample}/qc_trim.stdout.log"),
        stderr=ctx.res_path("logs/{sample}/qc_trim.stderr.log"),
    params:
        min_base_quality=config["fastp_min_base_quality"],
        min_read_length=config["fastp_min_read_length"],
        extra_args=config["fastp_extra_args"],
    threads: 4
    resources:
        mem_mb=4096,
    conda:
        "../envs/fastp.yaml"
    shell:
        """
        fastp --thread {threads} -i {input.r1:q} -I {input.r2:q} -o {output.r1:q} -O {output.r2:q} \
            -h {output.html:q} -j {output.json:q} \
            --qualified_quality_phred {params.min_base_quality} \
            --length_required {params.min_read_length} --dont_eval_duplication \
            {params.extra_args} > {log.stdout:q} 2> {log.stderr:q}
        """
