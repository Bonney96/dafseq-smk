# dafseq-smk

A reproducible, containerized **Snakemake** toolkit for processing **DAF-seq** data, built
to compose and **auto-track the Stergachis Lab** upstream tools
([DAF-QC-SMK](https://github.com/StergachisLab/DAF-QC-SMK),
[FiberHMM](https://github.com/fiberseq/FiberHMM),
[fibertools-rs](https://github.com/fiberseq/fibertools-rs),
[FIRE](https://github.com/fiberseq/FIRE)).

It is the Snakemake successor to the validated Nextflow `nf-dafseq` pipeline (kept frozen as
the regression oracle). The science is unchanged — the two core python scripts are reused
verbatim.

## Pipeline (Phase 1 — core processing)

```
1. minimap_align    minimap2 map-ont + read group         -> {sample}.bam
2. dafqc            DAF-QC-SMK (pinned submodule)          -> {sample}.decorated.reads.bam + QC
3. mark_duplicates  clustering combinatorial dedup         -> {sample}.mkdup.bam
4. phase_reads      phase by SNP/deletion (per-locus fan-out) -> hap1/hap2/non_phased tracks
```

## Single-molecule footprinting (Phase 3)

The step-1–4 tracks above are the *ensemble* view (fraction deaminated per position). The
paper's **single-molecule fiber plots** come from **FiberHMM** footprint calling on the
deduped Y/R BAM. This is wired as the opt-in `footprint` target:

```
dedup BAM --(fiberhmm-call --enzyme dddb)--> recalled BAM (ns/nl, as/al, MA/AQ tags)
          --(fiberhmm-extract)--> footprint / msp / tf / deam BED12 + bigBed  (IGV / FiberBrowser)
```

```bash
# after the core run (mkdup BAMs exist), build footprint tracks (conda; FiberHMM is pip-only)
pixi run snakemake footprint --workflow-profile profiles/footprint \
    --config samplesheet=config/samplesheet.hoxa.tsv
```

Outputs land in `results/<sample>/footprint/`: `<sample>.recalled.bam` (per-molecule
footprint/MSP/TF tags — the fiber-plot source) and `*_footprint.bb / *_msp.bb / *_tf.bb /
*_deam.bb` (load in IGV or [FiberBrowser](https://fiberseq.github.io/)). See
[`docs/FOOTPRINTING.md`](docs/FOOTPRINTING.md). FIRE (regulatory-element calling) is a
future addition.

## Quick start

```bash
module load apptainer                       # tool containers
pixi install                                # snakemake that drives the workflow
git submodule update --init --recursive     # pin DAF-QC-SMK

# dry-run, then run locally
pixi run snakemake -n --workflow-profile profiles/default
pixi run snakemake    --workflow-profile profiles/default

# on the WashU SLURM cluster
pixi run snakemake    --workflow-profile profiles/washu

# a different samplesheet (e.g. the HOXA multi-amplicon pool)
pixi run snakemake --workflow-profile profiles/default \
    --config samplesheet=config/samplesheet.hoxa.tsv
```

Software is delivered as containers via apptainer by default (`software-deployment-method:
apptainer`); per-rule conda envs (`workflow/envs/*.yaml`) are the portable alternative via
`--software-deployment-method conda`.

## Samplesheet

TSV with columns `sample, fastq, regions, phase_type, phase_value`:

| phase_type | phase_value |
|---|---|
| `none` (or empty) | — (no phasing) |
| `snp` | `chr:pos,ref,alt` |
| `del` | `chr:start-end` |
| `multi` | `label=value;label=value;...` (value = snp or del; type inferred by a comma) |

A `multi` pool runs steps 1–3 **once** (DAFQC decoration is pool-level — never split a pool
per-amplicon) and fans out into one phasing job per locus, named `<sample>.<label>`.

## Reproducibility & auto-update (CI/CD)

Every upstream dependency is pinned, and pins are bumped by **Renovate** PRs (`renovate.json`)
that only merge when green — DAF-QC-SMK as a submodule SHA (tracks `main`), tool versions via
the conda envs, the Snakemake driver via `pixi.lock`; FiberHMM/fibertools/FIRE join in Phase 3.
CI (`.github/workflows/ci.yml`) lints + dry-runs `.tests/` on every PR; the full oracle
regression is the cluster gate `scripts/check_regression.sh`. See
[`docs/AUTO_UPDATE.md`](docs/AUTO_UPDATE.md) for the full design.

## Regression oracle

Outputs must match the frozen `nf-dafseq` run exactly:
MOLM13 GATA2 del **213/331**, 287XL snp **301/151**;
HOXA_POOL pooled dedup **95/95/304/302/302/611**.
