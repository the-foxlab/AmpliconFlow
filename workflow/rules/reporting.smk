# Amplicon track conversion, BAMdash visualization, and aggregated run summary report rules.


rule primers_to_amplicons:
    """Derive an amplicon interval BED file from paired primer BED entries for BAMdash track visualization."""
    input:
        bed=lambda wildcards: SAMPLES_MAP[wildcards.sample]["bed"],
        script=workflow.source_path("../scripts/primers_to_amplicons.py"),
    output:
        bed=temp(_append_res_dir("{sample}/{sample}.amplicons.bed")),
    log:
        stdout=_append_res_dir("logs/{sample}/primers_to_amplicons.stdout.log"),
        stderr=_append_res_dir("logs/{sample}/primers_to_amplicons.stderr.log"),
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
        bam=_append_res_dir("{sample}/{sample}.bam"),
        bai=_append_res_dir("{sample}/{sample}.bam.bai"),
        vcf=_append_res_dir("{sample}/{sample}.vcf"),
        amplicon_bed=_amplicon_bed,
    output:
        bamdash_dir=temp(directory(_append_res_dir("{sample}/.bamdash"))),
        html=_append_res_dir("{sample}/{sample}_plot.html"),
    log:
        stdout=_append_res_dir("logs/{sample}/visualize_bam_bamdash.stdout.log"),
        stderr=_append_res_dir("logs/{sample}/visualize_bam_bamdash.stderr.log"),
    params:
        prefix=lambda wildcards, output: f"{output.bamdash_dir}/{wildcards.sample}_plot",
        bs=config.get("bamdash_bs", 10),
        coverage=config.get("bamdash_coverage", 10),
        quality=config.get("bamdash_quality", 30),
        filetype="html svg" if config.get("bamdash_static", True) else "html",
        offline="--offline" if config.get("bamdash_offline", True) else "--no-offline",
        add_track=lambda wildcards: (
            [SAMPLES_MAP[wildcards.sample]["bed"], _amplicon_bed(wildcards)]
            if SAMPLES_MAP[wildcards.sample]["bed"]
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
        bamdash --bam {input.bam:q} -bs {params.bs} -c {params.coverage} -s {params.filetype} -q {params.quality} \
            -p {params.prefix:q} -t {input.vcf:q} {params.add_track:q} {params.offline} --dump \
            > {log.stdout:q} 2> {log.stderr:q}
        cp {params.prefix:q}.html {output.html:q}
        """


rule create_run_report:
    """Aggregate BAMdash sidecars, variant tables, and optional ResPro links into an HTML run summary report."""
    input:
        bamdash_dirs=collect(_append_res_dir("{sample}/.bamdash"), sample=SAMPLES),
        variants=collect(_append_res_dir("{sample}/{sample}_variants.tsv"), sample=SAMPLES),
        respro=[
            _append_res_dir(f"{sample}/{sample}.respro.html")
            for sample in SAMPLES
            if SAMPLES_MAP[sample].get("respro_db")
        ],
        sample_sheet=config["sample_sheet"],
    output:
        html=_append_res_dir("report_summary.html"),
        bamdash_dirs_txt=temp(_append_res_dir("bamdash_dirs.txt")),
        references_txt=temp(_append_res_dir("references.txt")),
        variants_txt=temp(_append_res_dir("variants.txt")),
        respro_reports_txt=temp(_append_res_dir("respro_reports.txt")),
        config_yaml=temp(_append_res_dir("report_config.yaml")),
    log:
        stdout=_append_res_dir("logs/create_run_report.stdout.log"),
        stderr=_append_res_dir("logs/create_run_report.stderr.log"),
    params:
        references=lambda wildcards: json.dumps(
            {sample: SAMPLES_MAP[sample]["references"] for sample in SAMPLES}
        ),
        respro_reports=lambda wildcards: json.dumps(
            {
                sample: f"{sample}/{sample}.respro.html"
                for sample in SAMPLES
                if SAMPLES_MAP[sample].get("respro_db")
            }
        ),
        config_yaml=lambda wildcards: yaml.safe_dump(
            config, sort_keys=False, default_flow_style=False
        ).rstrip("\n"),
        svg="--svg" if config.get("bamdash_static", True) else "--no-svg",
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
            {params.svg} \
            --output {output.html:q} \
            > {log.stdout:q} 2> {log.stderr:q}
        """
