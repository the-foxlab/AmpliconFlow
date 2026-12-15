# Read alignment, per-reference BAM splitting, and amplicon primer trimming rules.


rule map_reads:
    """Map QC-trimmed paired reads with BWA MEM, sort, filter by SAM flags/MAPQ, and index."""
    input:
        unpack(ctx.get_bwa_files),
        r1=ctx.res_path("{sample}/qc/{sample}_R1.fastq.gz"),
        r2=ctx.res_path("{sample}/qc/{sample}_R2.fastq.gz"),
    output:
        sorted_bam=temp(ctx.res_path("{sample}/mapping/{sample}.sorted.bam")),
        filtered_bam=temp(ctx.res_path("{sample}/mapping/{sample}.sorted.filtered.bam")),
        filtered_bai=temp(ctx.res_path("{sample}/mapping/{sample}.sorted.filtered.bam.bai")),
    log:
        stdout=ctx.res_path("logs/{sample}/map_reads.stdout.log"),
        stderr=ctx.res_path("logs/{sample}/map_reads.stderr.log"),
    params:
        min_alignment_score=config["bwa_min_alignment_score"],
        max_xa_hits=config["bwa_max_xa_hits"],
        extra_args=config["bwa_extra_args"],
        required_sam_flags=config["mapping_required_sam_flags"],
        excluded_sam_flags=config["mapping_excluded_sam_flags"],
        min_mapq=config["mapping_min_mapq"],
    threads: 16
    resources:
        mem_mb=8192,
    conda:
        "../envs/aln.yaml"
    shell:
        """
        bwa mem -t {threads} -T {params.min_alignment_score} -h {params.max_xa_hits} {params.extra_args} {input.ref:q} {input.r1:q} {input.r2:q} 2> {log.stderr:q} \
            | samtools sort -o {output.sorted_bam:q} - > {log.stdout:q} 2>> {log.stderr:q};
        samtools view -b -f {params.required_sam_flags} -F {params.excluded_sam_flags} -q {params.min_mapq} -o {output.filtered_bam:q} {output.sorted_bam:q} >> {log.stdout:q} 2>> {log.stderr:q};
        samtools index {output.filtered_bam:q} >> {log.stdout:q} 2>> {log.stderr:q};
        """


rule split_bam_by_reference:
    """Extract and index alignments belonging to a single reference contig."""
    input:
        filtered_bam=ctx.res_path("{sample}/mapping/{sample}.sorted.filtered.bam"),
        filtered_bai=ctx.res_path("{sample}/mapping/{sample}.sorted.filtered.bam.bai"),
    output:
        bam=temp(ctx.res_path("{sample}/mapping/{sample}_{reference}.sorted.filtered.bam")),
        bai=temp(ctx.res_path("{sample}/mapping/{sample}_{reference}.sorted.filtered.bam.bai")),
    log:
        stdout=ctx.res_path("logs/{sample}/split_bam_{reference}.stdout.log"),
        stderr=ctx.res_path("logs/{sample}/split_bam_{reference}.stderr.log"),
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
        split_bam=ctx.res_path("{sample}/mapping/{sample}_{reference}.sorted.filtered.bam"),
    output:
        temp_bam=temp(ctx.res_path("{sample}/mapping/{sample}_{reference}.temp.bam")),
        bam_trimmed=temp(ctx.res_path("{sample}/mapping/{sample}_{reference}.sorted.filtered.trimmed.bam")),
        bai_trimmed=temp(ctx.res_path("{sample}/mapping/{sample}_{reference}.sorted.filtered.trimmed.bam.bai")),
    log:
        stdout=ctx.res_path("logs/{sample}/trim_bam_{reference}.stdout.log"),
        stderr=ctx.res_path("logs/{sample}/trim_bam_{reference}.stderr.log"),
    params:
        primer_bed=lambda wildcards: ctx.samples_map[wildcards.sample].bed,
        output_prefix=lambda wildcards: ctx.res_path(
            f"{wildcards.sample}/mapping/{wildcards.sample}_{wildcards.reference}.temp.bam"
        ),
        min_read_length=config["ivar_trim_min_read_length"],
        primer_offset=config["ivar_trim_primer_offset"],
        min_base_quality=config["ivar_trim_min_base_quality"],
        sliding_window_size=config["ivar_trim_sliding_window_size"],
    threads: 1
    resources:
        mem_mb=4096,
    conda:
        "../envs/aln.yaml"
    shell:
        """
        echo "$(date '+%Y-%m-%d %H:%M:%S') Starting ivar trim" >> {log.stdout:q};
        ivar trim -i {input.split_bam:q} -b {params.primer_bed:q} -p {params.output_prefix:q} \
            -x {params.primer_offset} -e -m {params.min_read_length} -q {params.min_base_quality} -s {params.sliding_window_size} >> {log.stdout:q} 2>> {log.stderr:q};
        echo "$(date '+%Y-%m-%d %H:%M:%S') Done with ivar trim" >> {log.stdout:q};
        samtools sort -o {output.bam_trimmed:q} {output.temp_bam:q} >> {log.stdout:q} 2>> {log.stderr:q};
        samtools index {output.bam_trimmed:q} >> {log.stdout:q} 2>> {log.stderr:q};
        """
