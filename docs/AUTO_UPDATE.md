# Reproducibility & auto-update (CI/CD design)

`dafseq-smk` is built to **auto-track the Stergachis Lab upstream tools while staying
reproducible**. The two goals are reconciled the CI/CD way: every upstream dependency is
**pinned**, pins are **bumped automatically by Renovate** as one PR per dependency, and a PR
only merges when **CI is green**. Nothing floats; nothing updates silently.

## What is pinned, and how it auto-updates

| Dependency | Pin | Auto-update mechanism |
|---|---|---|
| **DAF-QC-SMK** (Stergachis) | git submodule SHA (`subworkflows/DAF-QC-SMK`, tracks `main`) | Renovate `git-submodules` → PR bumping the SHA |
| **Tool versions** (minimap2, samtools, pysam, …) | `workflow/envs/*.yaml` (`pkg=ver`) | Renovate custom regex manager (bioconda datasource) |
| **Snakemake driver** | `pixi.lock` | Renovate `lockFileMaintenance` |
| **FiberHMM / fibertools / FIRE** (Phase 3) | pip pin / bioconda pin / submodule tag | Renovate pip / conda / git-submodules (added with Phase 3) |

DAF-QC-SMK publishes **no git tags** (moving `main`), so it is pinned by **commit SHA** and the
submodule tracks `main`; Renovate proposes each new commit as a reviewable PR. This is the
mechanism that keeps us current with Stergachis Lab without giving up reproducibility.

See `renovate.json` for the live config.

## The two-tier verification gate

Running the full pipeline needs cluster data and multi-GB containers, so it cannot run on
GitHub-hosted runners. Verification is therefore split:

1. **CI (GitHub Actions, every PR)** — `.github/workflows/ci.yml`. Lints (advisory) and
   **dry-runs** the workflow against the synthetic `.tests/` case: validates samplesheet
   parsing, schema validation, DAG construction, and the multi-locus phasing fan-out. Cheap,
   fast, no containers. This is the blocking gate for wiring/structure regressions.

2. **Regression (cluster, before accepting an upstream bump)** — `scripts/check_regression.sh`.
   After a real MOLM13 + HOXA run it asserts the outputs reproduce the frozen `nf-dafseq`
   oracle **exactly**:
   - MOLM13 GATA2 del **213/331**, 287XL snp **301/151**
   - HOXA_POOL pooled dedup **95/95/304/302/302/611**
   - HOXA phasing 1_1=43/29, 8_24=5/4, 3_72=224/64, 4_86=239/50, 9_9=241/57

   ```bash
   scripts/check_regression.sh \
       --molm13-log reg_molm13.log \
       --hoxa-log   reg_hoxa.log \
       --hoxa-bam   results/HOXA_POOL/dedup/HOXA_POOL.mkdup.bam
   ```

   Run this on the cluster when reviewing a Renovate PR that bumps DAF-QC-SMK or a tool pin: a
   green submodule/tool bump that still reproduces the oracle is safe to merge; a deviation is a
   real upstream behaviour change to investigate before accepting.

> The metric is the **phase-step stdout** classification counts (`hapN_reads_*=`), not `HP:i:`
> tags in the BAM (a smaller post-filter subset — same ratio, different absolute numbers).
