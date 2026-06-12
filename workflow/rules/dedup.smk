# Step 3: clustering-based combinatorial dedup on the decorated BAM.
# Reuses scripts/mark_duplicates.decorated.py verbatim from nf-dafseq.


rule mark_duplicates:
    input:
        bam=f"{OUTDIR}/{{sample}}/align/{{sample}}.decorated.reads.bam",
        bai=f"{OUTDIR}/{{sample}}/align/{{sample}}.decorated.reads.bam.bai",
    output:
        bam=f"{OUTDIR}/{{sample}}/dedup/{{sample}}.mkdup.bam",
        bai=f"{OUTDIR}/{{sample}}/dedup/{{sample}}.mkdup.bam.bai",
    params:
        regions=lambda wc: SAMPLES[wc.sample]["regions"],
        outdir=lambda wc: f"{OUTDIR}/{wc.sample}/dedup",
        scripts=SCRIPTS_DIR,
    threads: 8
    resources:
        mem_mb=16000,
        runtime=240,
    conda:
        "../envs/dedup.yaml"
    container:
        "docker://ghcr.io/dhslab/docker-dafseq:latest"
    shell:
        r"""
        if [ -n "${{APPTAINER_CONTAINER:-}}${{SINGULARITY_CONTAINER:-}}" ] || [ -f /.dockerenv ]; then
            export HOME="$PWD"
        fi
        mkdir -p {params.outdir}

        # regions string (comma-separated chr:start-end) -> BED
        echo "{params.regions}" | tr ',' '\n' \
            | awk -F'[:-]' 'NF>=3 {{print $1"\t"$2"\t"$3}}' > {params.outdir}/regions.bed

        python {params.scripts}/mark_duplicates.decorated.py \
            -i {input.bam} \
            -o {params.outdir}/{wildcards.sample} \
            -b {params.outdir}/regions.bed

        samtools index {output.bam}
        """
