# Amplicon track conversion, BAMdash visualization, and aggregated run summary report rules.

import json
import yaml


rule primers_to_amplicons:
    """Derive an amplicon interval BED file from paired primer BED entries for BAMdash track visualization."""
    input:
        bed=lambda wildcards: ctx.samples_map[wildcards.sample].bed,
        script=workflow.source_path("../scripts/primers_to_amplicons.py"),
    output:
        bed=temp(ctx.res_path("{sample}/{sample}.amplicons.bed")),
    log:
        stdout=ctx.res_path("logs/{sample}/primers_to_amplicons.stdout.log"),
        stderr=ctx.res_path("logs/{sample}/primers_to_amplicons.stderr.log"),
    threads: 1
    resources:
        mem_mb=1024,
    conda:
        "../envs/primers_to_amplicons.yaml"
    shell:
        """
        python {input.script:q} {input.bed:q} {output.bed:q} \
            > {log.stdout:q} 2> {log.stderr:q}
        """


rule visualize_bam_bamdash:
    """Generate interactive BAMdash coverage visualizations and sidecar statistics for a sample."""
    input:
        bam=ctx.res_path("{sample}/{sample}.bam"),
        bai=ctx.res_path("{sample}/{sample}.bam.bai"),
        vcf=ctx.res_path("{sample}/{sample}.vcf"),
        amplicon_bed=ctx.get_amplicon_bed,
    output:
        bamdash_dir=temp(directory(ctx.res_path("{sample}/.bamdash"))),
        html=ctx.res_path("{sample}/{sample}_plot.html"),
    log:
        stdout=ctx.res_path("logs/{sample}/visualize_bam_bamdash.stdout.log"),
        stderr=ctx.res_path("logs/{sample}/visualize_bam_bamdash.stderr.log"),
    params:
        output_prefix=lambda wildcards, output: f"{output.bamdash_dir}/{wildcards.sample}_plot",
        bin_size=config["bamdash_bin_size"],
        min_coverage_threshold=config["bamdash_min_coverage_threshold"],
        min_base_quality=config["bamdash_min_base_quality"],
        output_formats="html svg" if config["bamdash_export_svg"] else "html",
        offline_flag="--offline" if config["bamdash_offline_mode"] else "--no-offline",
        bed_tracks=lambda wildcards: (
            [ctx.samples_map[wildcards.sample].bed, ctx.get_amplicon_bed(wildcards)]
            if ctx.samples_map[wildcards.sample].is_trimmed
            else []
        ),
    threads: 1
    resources:
        mem_mb=4096,
    conda:
        "../envs/bamdash.yaml"
    shell:
        """
        mkdir -p {output.bamdash_dir:q}
        bamdash --bam {input.bam:q} -bs {params.bin_size} -c {params.min_coverage_threshold} \
            -s {params.output_formats} -q {params.min_base_quality} \
            -p {params.output_prefix:q} -t {input.vcf:q} {params.bed_tracks:q} {params.offline_flag} --dump \
            > {log.stdout:q} 2> {log.stderr:q}
        cp {params.output_prefix:q}.html {output.html:q}
        """


rule create_run_report:
    """Aggregate BAMdash sidecars, variant tables, and optional ResPro links into an HTML run summary report."""
    input:
        bamdash_dirs=collect(ctx.res_path("{sample}/.bamdash"), sample=ctx.samples),
        variants=collect(ctx.res_path("{sample}/{sample}_variants.tsv"), sample=ctx.samples),
        respro=[
            ctx.res_path(f"{sample}/{sample}.respro.html")
            for sample in ctx.samples
            if ctx.samples_map[sample].has_respro_db
        ],
        sample_sheet=config["sample_sheet"],
    output:
        html=ctx.res_path("report_summary.html"),
        bamdash_dirs_txt=temp(ctx.res_path("bamdash_dirs.txt")),
        references_txt=temp(ctx.res_path("references.txt")),
        variants_txt=temp(ctx.res_path("variants.txt")),
        respro_reports_txt=temp(ctx.res_path("respro_reports.txt")),
        config_yaml=temp(ctx.res_path("report_config.yaml")),
    log:
        stdout=ctx.res_path("logs/create_run_report.stdout.log"),
        stderr=ctx.res_path("logs/create_run_report.stderr.log"),
    params:
        references=lambda wildcards: json.dumps(
            {sample: ctx.samples_map[sample].references for sample in ctx.samples}
        ),
        respro_reports=lambda wildcards: json.dumps(
            {
                sample: f"{sample}/{sample}.respro.html"
                for sample in ctx.samples
                if ctx.samples_map[sample].has_respro_db
            }
        ),
        config_yaml=lambda wildcards: yaml.safe_dump(
            config, sort_keys=False, default_flow_style=False
        ).rstrip("\n"),
        export_svg_flag="--svg" if config["bamdash_export_svg"] else "--no-svg",
        script=str(Path(workflow.basedir) / "scripts/report_summary.py"),
    threads: 1
    resources:
        mem_mb=2048,
    conda:
        "../envs/report.yaml"
    shell:
        """
        printf '%s\\n' {input.bamdash_dirs:q} > {output.bamdash_dirs_txt:q}
        printf '%s\\n' {params.references:q} > {output.references_txt:q}
        printf '%s\\n' {input.variants:q} > {output.variants_txt:q}
        printf '%s\\n' {params.respro_reports:q} > {output.respro_reports_txt:q}
        printf '%s\\n' {params.config_yaml:q} > {output.config_yaml:q}
        python {params.script:q} \
            --bamdash-dirs {output.bamdash_dirs_txt:q} \
            --variants {output.variants_txt:q} \
            --references {output.references_txt:q} \
            --respro-reports {output.respro_reports_txt:q} \
            --config {output.config_yaml:q} \
            --sample-sheet {input.sample_sheet:q} \
            {params.export_svg_flag} \
            --output {output.html:q} \
            > {log.stdout:q} 2> {log.stderr:q}
        """
