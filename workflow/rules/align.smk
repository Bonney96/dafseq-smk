# Step 1: map ONT reads with minimap2, add a read group, sort + index.


rule minimap_align:
    input:
        fastq=lambda wc: SAMPLES[wc.sample]["fastq"],
        ref=config["ref"],
    output:
        bam=f"{OUTDIR}/{{sample}}/align/{{sample}}.bam",
        bai=f"{OUTDIR}/{{sample}}/align/{{sample}}.bam.bai",
    threads: 8
    resources:
        mem_mb=16000,
        runtime=240,
    conda:
        "../envs/align.yaml"
    container:
        "docker://ghcr.io/dhslab/docker-dafseq:latest"
    shell:
        r"""
        minimap2 -ax map-ont -t {threads} \
            -R "@RG\tID:{wildcards.sample}\tSM:{wildcards.sample}\tLB:{wildcards.sample}" \
            {input.ref} {input.fastq} \
        | samtools view -bS - \
        | samtools sort -@ {threads} -o {output.bam}
        samtools index {output.bam}
        """
