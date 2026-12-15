# Read quality control and adapter/quality trimming rules.


rule qc_trim:
    """Run fastp adapter/quality trimming and generate per-sample QC HTML and JSON reports."""
    input:
        r1=lambda wildcards: SAMPLES_MAP[wildcards.sample]["r1"],
        r2=lambda wildcards: SAMPLES_MAP[wildcards.sample]["r2"],
    output:
        r1=temp(_append_res_dir("{sample}/qc/{sample}_R1.fastq.gz")),
        r2=temp(_append_res_dir("{sample}/qc/{sample}_R2.fastq.gz")),
        html=_append_res_dir("{sample}/{sample}.fastp.html"),
        json=temp(_append_res_dir("{sample}/qc/{sample}.json")),
    log:
        stdout=_append_res_dir("logs/{sample}/qc_trim.stdout.log"),
        stderr=_append_res_dir("logs/{sample}/qc_trim.stderr.log"),
    params:
        min_quality=config.get("fastp_min_base_quality", 20),
        min_length=config.get("fastp_min_read_length", 30),
        extra=config.get("fastp_extra", ""),
    threads: 4
    resources:
        mem_mb=4096,
    conda:
        "../envs/fastp.yaml"
    shell:
        """
        fastp --thread {threads} -i {input.r1:q} -I {input.r2:q} -o {output.r1:q} -O {output.r2:q} \
            -h {output.html:q} -j {output.json:q} \
            --qualified_quality_phred {params.min_quality} \
            --length_required {params.min_length} --dont_eval_duplication \
            {params.extra} > {log.stdout:q} 2> {log.stderr:q}
        """
