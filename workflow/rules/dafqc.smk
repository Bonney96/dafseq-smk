# Step 2: QC + strand decoration via the published DAF-QC-SMK Snakemake workflow,
# pinned as the subworkflows/DAF-QC-SMK submodule (so Renovate can auto-bump its commit).
#
# DAF-QC-SMK is run in an isolated per-sample work dir (its own results/ + .snakemake),
# then the decorated BAM is copied to the canonical location. This mirrors the validated
# nf-dafseq behaviour, including its container-vs-pixi auto-detection:
#   * inside a container engine (--sdm apptainer -> docker-dafqc image): invoke snakemake
#     straight from the image's prebuilt pixi env + baked /opt/DAF-QC-SMK + prebuilt envs.
#   * otherwise (bare / module-based cluster): `pixi run` against the pinned submodule,
#     building DAF-QC-SMK's conda envs into a persistent prefix.
# Either way DAF-QC-SMK's own conda envs supply its tools (--software-deployment-method conda).
#
# DAFQC strand decoration is a POOL-LEVEL operation: it runs once per (pooled) sample and
# must never be split per-amplicon.


rule dafqc:
    input:
        bam=f"{OUTDIR}/{{sample}}/align/{{sample}}.bam",
        bai=f"{OUTDIR}/{{sample}}/align/{{sample}}.bam.bai",
        ref=config["ref"],
    output:
        bam=f"{OUTDIR}/{{sample}}/align/{{sample}}.decorated.reads.bam",
        bai=f"{OUTDIR}/{{sample}}/align/{{sample}}.decorated.reads.bam.bai",
    params:
        work=lambda wc: f"{OUTDIR}/{wc.sample}/_dafqc",
        qcdir=lambda wc: f"{OUTDIR}/{wc.sample}/qc",
        regions=lambda wc: SAMPLES[wc.sample]["regions"],
        platform=config["platform"],
        is_fastq="True" if config["is_fastq"] else "False",
        chimera=config["chimera_cutoff"],
        min_deam=config["min_deamination_count"],
        end_tol=config["end_tolerance"],
        dsample=config["decorated_samplesize"],
        benchmark="True" if config["benchmark"] else "False",
        repo_pixi=config["dafqc_repo_pixi"],
        repo_container=config["dafqc_repo_container"],
        cprefix_pixi=config["conda_prefix_pixi"],
        cprefix_container=config["conda_prefix_container"],
    threads: 16
    resources:
        mem_mb=32000,
        runtime=480,
    container:
        "docker://ghcr.io/dhslab/docker-dafqc:latest"
    shell:
        r"""
        set -euo pipefail
        WORK="{params.work}"
        rm -rf "$WORK"; mkdir -p "$WORK"

        # Container runtimes bind $HOME read-only; snakemake/pixi/matplotlib want to write
        # caches there. Inside a container, point HOME at the writable work dir and use the
        # image's baked repo + prebuilt conda envs. Otherwise use the pinned submodule + a
        # persistent local conda prefix via pixi.
        IN_CONTAINER=0
        if [ -n "${{APPTAINER_CONTAINER:-}}${{SINGULARITY_CONTAINER:-}}" ] || [ -f /.dockerenv ]; then
            IN_CONTAINER=1
            export HOME="$WORK"
            REPO="{params.repo_container}"
            CPREFIX="{params.cprefix_container}"
        else
            REPO="$(realpath {params.repo_pixi})"
            CPREFIX="{params.cprefix_pixi}"
        fi

        # per-sample manifest + config for DAF-QC-SMK (absolute paths so --directory is safe)
        printf 'sample\tfile\tregs\n'                                  >  "$WORK/config.tbl"
        printf '%s\t%s\t%s\n' "{wildcards.sample}" "$(realpath {input.bam})" "{params.regions}" >> "$WORK/config.tbl"

        cat > "$WORK/config.yaml" <<EOF
ref: $(realpath {input.ref})
manifest: $(realpath "$WORK/config.tbl")
platform: {params.platform}
is_fastq: {params.is_fastq}
chimera_cutoff: {params.chimera}
min_deamination_count: {params.min_deam}
end_tolerance: {params.end_tol}
decorated_samplesize: {params.dsample}
benchmark: {params.benchmark}
EOF

        mkdir -p "$CPREFIX"
        export SNAKEMAKE_CONDA_PREFIX="$CPREFIX"

        if [ "$IN_CONTAINER" = 1 ]; then
            export PATH="$REPO/.pixi/envs/default/bin:$PATH"
            snakemake -s "$REPO/workflow/Snakefile" \
                --configfile "$WORK/config.yaml" --directory "$WORK" \
                --software-deployment-method conda --conda-prefix "$CPREFIX" \
                --cores {threads} -k
        else
            pixi run --manifest-path "$REPO/pixi.toml" \
                snakemake -s "$REPO/workflow/Snakefile" \
                --configfile "$WORK/config.yaml" --directory "$WORK" \
                --software-deployment-method conda --conda-prefix "$CPREFIX" \
                --cores {threads} -k
        fi

        cp "$WORK/results/{wildcards.sample}/align/{wildcards.sample}.decorated.reads.bam"     "{output.bam}"
        cp "$WORK/results/{wildcards.sample}/align/{wildcards.sample}.decorated.reads.bam.bai" "{output.bai}"
        if [ -d "$WORK/results/{wildcards.sample}/qc" ]; then
            rm -rf "{params.qcdir}"
            cp -r "$WORK/results/{wildcards.sample}/qc" "{params.qcdir}"
        fi
        """
