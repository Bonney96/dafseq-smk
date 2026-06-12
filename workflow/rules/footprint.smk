# Phase 3: single-molecule footprinting (FiberHMM) — the step that produces the paper's
# single-molecule fiber data (the bedGraph/bigWig tracks from step 4 are the ensemble view).
#
#   dedup Y/R BAM --(fiberhmm-call --enzyme dddb)--> recalled BAM (ns/nl, as/al, MA/AQ tags)
#                 --(fiberhmm-extract)--> footprint / msp / tf / deam BED12 + bigBed
#
# Runs on the pooled deduped BAM (all strands, all reads) — the right footprint input.
# FiberHMM auto-detects the Y/R IUPAC encoding (no reference needed). FiberHMM is pip-only,
# so these rules use a `conda:` env (pip-installed) rather than the dhslab apptainer images;
# run them with `--software-deployment-method conda` (see profiles/footprint).


def footprint_targets():
    """bigBed footprint/MSP/TF/deam tracks per sample (loadable in IGV / FiberBrowser)."""
    t = []
    for s in SAMPLES:
        base = f"{OUTDIR}/{s}/footprint/{s}.recalled"
        t += [f"{base}_footprint.bb", f"{base}_msp.bb", f"{base}_tf.bb", f"{base}_deam.bb"]
    return t


rule footprint:
    """Aggregate target: build footprint tracks for every sample."""
    input:
        footprint_targets(),


rule fiberhmm_call:
    input:
        bam=f"{OUTDIR}/{{sample}}/dedup/{{sample}}.mkdup.bam",
        bai=f"{OUTDIR}/{{sample}}/dedup/{{sample}}.mkdup.bam.bai",
    output:
        bam=f"{OUTDIR}/{{sample}}/footprint/{{sample}}.recalled.bam",
        bai=f"{OUTDIR}/{{sample}}/footprint/{{sample}}.recalled.bam.bai",
    params:
        enzyme=config["footprint"]["enzyme"],
        extra=config["footprint"].get("call_extra", ""),
    threads: 8
    resources:
        mem_mb=16000,
        runtime=240,
    conda:
        "../envs/footprint.yaml"
    shell:
        r"""
        if [ -n "${{APPTAINER_CONTAINER:-}}${{SINGULARITY_CONTAINER:-}}" ] || [ -f /.dockerenv ]; then
            export HOME="$PWD"
        fi
        fiberhmm-call -i {input.bam} -o {output.bam} \
            --enzyme {params.enzyme} -c {threads} --region-parallel {params.extra}
        """


rule fiberhmm_extract:
    input:
        bam=f"{OUTDIR}/{{sample}}/footprint/{{sample}}.recalled.bam",
        bai=f"{OUTDIR}/{{sample}}/footprint/{{sample}}.recalled.bam.bai",
    output:
        footprint=f"{OUTDIR}/{{sample}}/footprint/{{sample}}.recalled_footprint.bb",
        msp=f"{OUTDIR}/{{sample}}/footprint/{{sample}}.recalled_msp.bb",
        tf=f"{OUTDIR}/{{sample}}/footprint/{{sample}}.recalled_tf.bb",
        deam=f"{OUTDIR}/{{sample}}/footprint/{{sample}}.recalled_deam.bb",
    params:
        outdir=f"{OUTDIR}/{{sample}}/footprint",
    threads: 4
    resources:
        mem_mb=8000,
        runtime=120,
    conda:
        "../envs/footprint.yaml"
    shell:
        r"""
        if [ -n "${{APPTAINER_CONTAINER:-}}${{SINGULARITY_CONTAINER:-}}" ] || [ -f /.dockerenv ]; then
            export HOME="$PWD"
        fi
        fiberhmm-extract -i {input.bam} -o {params.outdir} \
            --footprint --msp --tf --deam -c {threads}
        """
