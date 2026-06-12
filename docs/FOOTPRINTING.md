# Single-molecule footprinting (FiberHMM)

The core pipeline (steps 1–4) produces processed, decorated, phased BAMs and **ensemble**
deamination tracks (bedGraph/bigWig = fraction of molecules deaminated per position). The
DAF-seq paper's figures are **single-molecule fiber plots** — each molecule drawn as its own
row with protected (footprint) vs accessible (deaminated) stretches. Those require a
per-molecule **footprint caller**, which is this stage.

This is the canonical Stergachis Lab downstream
([guide](https://fiberseq.github.io/The-Guide-for-DAF-seq/)):
**DAF-QC → FiberHMM → FiberBrowser**.

## Flow

```
results/<sample>/dedup/<sample>.mkdup.bam        # deduped, Y/R-encoded, all strands
   │  rule fiberhmm_call   (fiberhmm-call --enzyme dddb --region-parallel)
   ▼
results/<sample>/footprint/<sample>.recalled.bam # + ns/nl, as/al, MA/AQ single-molecule tags
   │  rule fiberhmm_extract (fiberhmm-extract --footprint --msp --tf --deam)
   ▼
<sample>.recalled_{footprint,msp,tf,deam}.bb     # BED12 + bigBed for IGV / FiberBrowser
```

- **FiberHMM reads our BAM directly** — DAF deamination is already encoded as Y (C→T) / R
  (G→A) IUPAC bases, which `--enzyme dddb` auto-detects (no `--reference`, no `--mode`/`--seq`
  needed; it selects the `dddb_nanopore` DAF model). Verified: HOXA_POOL → 1,008 reads, 1,008
  with footprints; 15,112 footprints / 15,057 MSPs / 8,156 TF / 239,190 deam calls.
- Runs on the **pooled** deduped BAM (all strands, all reads) — the correct footprint input.
- `recalled.bam` is the **fiber-plot source** (per-molecule annotation in `MA:Z`/`AQ:B` +
  legacy `ns/nl` nucleosome and `as/al` MSP tags). The `*_*.bb` tracks load in IGV or
  [FiberBrowser](https://fiberseq.github.io/) for single-molecule browsing.

## Running

FiberHMM is **pip-only** (PyPI `fiberhmm`), so the footprint rules deploy via **conda**
(`workflow/envs/footprint.yaml`), not the apptainer images the core uses. Run the opt-in
`footprint` target with its profile, after the core run has produced the deduped BAMs:

```bash
pixi run snakemake footprint \
    --workflow-profile profiles/footprint \
    --config samplesheet=config/samplesheet.hoxa.tsv
```

`enzyme` (default `dddb`; also `ddda`, `hia5` for Fiber-seq) and `call_extra` are set under
`footprint:` in `config/config.yaml`. The FiberHMM version is pinned in `footprint.yaml`
(`fiberhmm==…`) and auto-bumped by Renovate (pypi datasource).

## Next (future)

- **fibertools (`ft`)** decoration / FiberBrowser rendering conventions.
- **FIRE** (Fiber-seq Inferred Regulatory Elements) as a downstream Snakemake module.
- Haplotype-resolved footprints (run on `mkdup.bam` carrying `HP`, vs the single-strand
  `filtered_phased.bam`).
