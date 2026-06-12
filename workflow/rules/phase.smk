# Step 4: phase reads by a known SNP or deletion; emit a phased BAM + hap1/hap2/non_phased
# bedGraphs (and bigWigs where a haplotype has signal). Reuses scripts/phase_reads_del.py
# verbatim from nf-dafseq (incl. the empty-bedgraph guard + strand-aware phasing).
#
# The phasing target is selected by wildcard {prefix}: "<sample>" for a single-target
# sample, "<sample>.<label>" for each locus of a 'multi' pool. Each target depends only on
# the deduped BAM + its locus, so re-phasing a new SNP does NOT re-run align/QC/dedup.


def _phase_dedup_bam(wc):
    s = PHASE_TARGETS[wc.prefix]["sample"]
    return f"{OUTDIR}/{s}/dedup/{s}.mkdup.bam"


rule phase_reads:
    input:
        bam=_phase_dedup_bam,
        bai=lambda wc: _phase_dedup_bam(wc) + ".bai",
    output:
        bam=f"{OUTDIR}/{{sample}}/phasing/{{prefix}}.filtered_phased.bam",
        bai=f"{OUTDIR}/{{sample}}/phasing/{{prefix}}.filtered_phased.bam.bai",
        non_phased=f"{OUTDIR}/{{sample}}/phasing/{{prefix}}.non_phased.bedgraph",
        hap1=f"{OUTDIR}/{{sample}}/phasing/{{prefix}}.hap1.bedgraph",
        hap2=f"{OUTDIR}/{{sample}}/phasing/{{prefix}}.hap2.bedgraph",
    params:
        outdir=lambda wc: f"{OUTDIR}/{wc.sample}/phasing",
        flag=lambda wc: "--snp" if PHASE_TARGETS[wc.prefix]["ptype"] == "snp" else "--del",
        value=lambda wc: PHASE_TARGETS[wc.prefix]["value"],
        extra=lambda wc: (
            f"--del-overlap-frac {config['del_overlap_frac']}"
            if PHASE_TARGETS[wc.prefix]["ptype"] == "del"
            else ""
        ),
        scripts=SCRIPTS_DIR,
    threads: 2
    resources:
        mem_mb=8000,
        runtime=60,
    conda:
        "../envs/phase.yaml"
    container:
        "docker://ghcr.io/dhslab/docker-dafseq:latest"
    shell:
        r"""
        if [ -n "${{APPTAINER_CONTAINER:-}}${{SINGULARITY_CONTAINER:-}}" ] || [ -f /.dockerenv ]; then
            export HOME="$PWD"
        fi
        mkdir -p {params.outdir}

        python {params.scripts}/phase_reads_del.py \
            --bam {input.bam} \
            {params.flag} '{params.value}' \
            {params.extra} \
            --results-path {params.outdir} \
            --sample-prefix {wildcards.prefix}
        """
