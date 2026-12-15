# Reference preparation rules: primer-end masking, unmasked staging, and BWA/samtools indexing.


rule mask_reference:
    """Mask outer primer regions of a reference FASTA using the configured primer BED file."""
    input:
        unpack(_get_masking_input),
        script=workflow.source_path("../scripts/mask_refs.py"),
    output:
        ref=temp(_append_res_dir("references/{hash_value}/{hash_value}.masked.fasta")),
    log:
        stdout=_append_res_dir("logs/mask_reference/{hash_value}.stdout.log"),
        stderr=_append_res_dir("logs/mask_reference/{hash_value}.stderr.log"),
    threads: 1
    resources:
        mem_mb=1024,
    conda:
        "../envs/mask_refs.yaml"
    shell:
        """
        python {input.script:q} --fasta {input.ref:q} --bed {input.bed:q} --output {output.ref:q} \
            > {log.stdout:q} 2> {log.stderr:q}
        """


rule copy_reference:
    """Stage an unmasked reference FASTA into the hashed reference cache directory."""
    input:
        ref=_get_reference_fasta,
    output:
        ref=temp(_append_res_dir("references/{hash_value}/{hash_value}.unmasked.fasta")),
    log:
        stdout=_append_res_dir("logs/copy_reference/{hash_value}.stdout.log"),
        stderr=_append_res_dir("logs/copy_reference/{hash_value}.stderr.log"),
    threads: 1
    resources:
        mem_mb=512,
    conda:
        "../envs/aln.yaml"
    shell:
        """
        cp {input.ref:q} {output.ref:q} > {log.stdout:q} 2> {log.stderr:q}
        """


rule prepare_reference:
    """Build samtools FASTA (.fai) and BWA index files for a staged reference FASTA."""
    input:
        ref=_append_res_dir("references/{hash_value}/{hash_value}.{ref_type}.fasta"),
    output:
        ref_fai=temp(_append_res_dir("references/{hash_value}/{hash_value}.{ref_type}.fasta.fai")),
        ref_amb=temp(_append_res_dir("references/{hash_value}/{hash_value}.{ref_type}.fasta.amb")),
        ref_ann=temp(_append_res_dir("references/{hash_value}/{hash_value}.{ref_type}.fasta.ann")),
        ref_bwt=temp(_append_res_dir("references/{hash_value}/{hash_value}.{ref_type}.fasta.bwt")),
        ref_pac=temp(_append_res_dir("references/{hash_value}/{hash_value}.{ref_type}.fasta.pac")),
        ref_sa=temp(_append_res_dir("references/{hash_value}/{hash_value}.{ref_type}.fasta.sa")),
    log:
        stdout=_append_res_dir("logs/prepare_reference/{hash_value}.{ref_type}.stdout.log"),
        stderr=_append_res_dir("logs/prepare_reference/{hash_value}.{ref_type}.stderr.log"),
    threads: 1
    resources:
        mem_mb=2048,
    conda:
        "../envs/aln.yaml"
    shell:
        """
        samtools faidx {input.ref:q} > {log.stdout:q} 2> {log.stderr:q}
        bwa index {input.ref:q} >> {log.stdout:q} 2>> {log.stderr:q}
        """
