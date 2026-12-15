# Read alignment, per-reference BAM splitting, and amplicon primer trimming rules.


rule map_reads:
    """Map QC-trimmed paired reads with BWA MEM, sort, filter by SAM flags/MAPQ, and index."""
    input:
        unpack(_all_bwa_files),
        r1=_append_res_dir("{sample}/qc/{sample}_R1.fastq.gz"),
        r2=_append_res_dir("{sample}/qc/{sample}_R2.fastq.gz"),
    output:
        sorted_bam=temp(_append_res_dir("{sample}/mapping/{sample}.sorted.bam")),
        filtered_bam=temp(_append_res_dir("{sample}/mapping/{sample}.sorted.filtered.bam")),
        filtered_bai=temp(_append_res_dir("{sample}/mapping/{sample}.sorted.filtered.bam.bai")),
    log:
        stdout=_append_res_dir("logs/{sample}/map_reads.stdout.log"),
        stderr=_append_res_dir("logs/{sample}/map_reads.stderr.log"),
    params:
        extra=config.get("bwa_mem_extra", ""),
        T=config.get("bwa_T", 30),
        h=config.get("bwa_h", 5),
        sam_f=config.get("samtools_filtering_post_mapping_f", "3"),
        sam_F=config.get("samtools_filtering_post_mapping_F", "4"),
        min_mapping_quality=config.get("samtools_filtering_post_mapping_q", 15),
    threads: 16
    resources:
        mem_mb=8192,
    conda:
        "../envs/aln.yaml"
    shell:
        """
        bwa mem -t {threads} -T {params.T} -h {params.h} {params.extra} {input.ref:q} {input.r1:q} {input.r2:q} 2> {log.stderr:q} \
            | samtools sort -o {output.sorted_bam:q} - > {log.stdout:q} 2>> {log.stderr:q};
        samtools view -b -f {params.sam_f} -F {params.sam_F} -q {params.min_mapping_quality} -o {output.filtered_bam:q} {output.sorted_bam:q} >> {log.stdout:q} 2>> {log.stderr:q};
        samtools index {output.filtered_bam:q} >> {log.stdout:q} 2>> {log.stderr:q};
        """


rule split_bam_by_reference:
    """Extract and index alignments belonging to a single reference contig."""
    input:
        filtered_bam=_append_res_dir("{sample}/mapping/{sample}.sorted.filtered.bam"),
        filtered_bai=_append_res_dir("{sample}/mapping/{sample}.sorted.filtered.bam.bai"),
    output:
        bam=temp(_append_res_dir("{sample}/mapping/{sample}_{reference}.sorted.filtered.bam")),
        bai=temp(_append_res_dir("{sample}/mapping/{sample}_{reference}.sorted.filtered.bam.bai")),
    log:
        stdout=_append_res_dir("logs/{sample}/split_bam_{reference}.stdout.log"),
        stderr=_append_res_dir("logs/{sample}/split_bam_{reference}.stderr.log"),
    threads: 1
    resources:
        mem_mb=2048,
    conda:
        "../envs/aln.yaml"
    shell:
        """
        samtools view -b -o {output.bam:q} {input.filtered_bam:q} {wildcards.reference:q} > {log.stdout:q} 2> {log.stderr:q}
        samtools index {output.bam:q} >> {log.stdout:q} 2>> {log.stderr:q}
        """


rule trim_bam:
    """Soft-clip amplicon primer sequences from a per-reference BAM using iVar trim, then sort and index."""
    input:
        split_bam=_append_res_dir("{sample}/mapping/{sample}_{reference}.sorted.filtered.bam"),
    output:
        temp_bam=temp(_append_res_dir("{sample}/mapping/{sample}_{reference}.temp.bam")),
        bam_trimmed=temp(_append_res_dir("{sample}/mapping/{sample}_{reference}.sorted.filtered.trimmed.bam")),
        bai_trimmed=temp(_append_res_dir("{sample}/mapping/{sample}_{reference}.sorted.filtered.trimmed.bam.bai")),
    log:
        stdout=_append_res_dir("logs/{sample}/trim_bam_{reference}.stdout.log"),
        stderr=_append_res_dir("logs/{sample}/trim_bam_{reference}.stderr.log"),
    params:
        bed_fn=lambda wildcards: SAMPLES_MAP[wildcards.sample]["bed"],
        prefix=lambda wildcards: _append_res_dir(
            f"{wildcards.sample}/mapping/{wildcards.sample}_{wildcards.reference}.temp.bam"
        ),
        min_len_after_trimming=config["ivar_min_length_after_trimming"],
        trim_offset=config["ivar_trim_offset"],
        trim_q=config["ivar_trim_q"],
        trim_s=config["ivar_trim_s"],
    threads: 1
    resources:
        mem_mb=4096,
    conda:
        "../envs/aln.yaml"
    shell:
        """
        echo "$(date '+%Y-%m-%d %H:%M:%S') Starting ivar trim" >> {log.stdout:q};
        ivar trim -i {input.split_bam:q} -b {params.bed_fn:q} -p {params.prefix:q} \
            -x {params.trim_offset} -e -m {params.min_len_after_trimming} -q {params.trim_q} -s {params.trim_s} >> {log.stdout:q} 2>> {log.stderr:q};
        echo "$(date '+%Y-%m-%d %H:%M:%S') Done with ivar trim" >> {log.stdout:q};
        samtools sort -o {output.bam_trimmed:q} {output.temp_bam:q} >> {log.stdout:q} 2>> {log.stderr:q};
        samtools index {output.bam_trimmed:q} >> {log.stdout:q} 2>> {log.stderr:q};
        """
