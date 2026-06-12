import os
import re

import pandas as pd
from snakemake.exceptions import WorkflowError
from snakemake.utils import validate

# --- config-derived constants ---------------------------------------------------------
OUTDIR = str(config.get("outdir", "results")).rstrip("/")
SCRIPTS_DIR = os.path.join(workflow.basedir, "scripts")

validate(config, os.path.join(workflow.basedir, "schemas", "config.schema.yaml"))

# --- samplesheet parsing (mirrors nf-dafseq main.nf) ----------------------------------
# Columns: sample, fastq, regions, phase_type, phase_value
#   phase_type in {snp, del, multi, none/empty}
#   multi packs targets as "label=value;label=value;..." (value = chr:pos,ref,alt snp,
#   or chr:start-end del; type inferred from the presence of a comma).
_NA = {"none", "na", "n/a", ".", "-", ""}


def _parse_samplesheet(path):
    df = pd.read_csv(path, sep="\t", dtype=str).fillna("")
    validate(df, os.path.join(workflow.basedir, "schemas", "samples.schema.yaml"))

    samples, targets = {}, {}
    for row in df.to_dict("records"):
        sample = row["sample"].strip()
        fastq = row["fastq"].strip()
        regions = row["regions"].strip()
        ptype = str(row.get("phase_type", "")).strip().lower()
        pval = str(row.get("phase_value", "")).strip()

        if ptype in _NA:
            ptype, pval = "", ""
        if pval in _NA:
            pval = ""
        if not sample or not fastq or not regions:
            raise WorkflowError(f"samplesheet row missing sample/fastq/regions: {row}")
        if sample in samples:
            raise WorkflowError(f"duplicate sample name in samplesheet: {sample}")

        samples[sample] = dict(
            fastq=fastq, regions=regions, phase_type=ptype, phase_value=pval
        )

        # Fan each sample out into zero-or-more per-locus phasing targets. Each target is
        # keyed by an output prefix: "<sample>" for a single-target sample, or
        # "<sample>.<label>" for each locus of a 'multi' pool.
        if ptype == "multi":
            parsed = [t for t in (x.strip() for x in pval.split(";")) if t]
            if not parsed:
                raise WorkflowError(
                    f"phase_type 'multi' set for '{sample}' but no targets parsed."
                )
            for t in parsed:
                bits = t.split("=", 1)
                if len(bits) != 2 or not bits[0].strip() or not bits[1].strip():
                    raise WorkflowError(
                        f"bad multi target '{t}' for '{sample}': expected "
                        f"'label=chr:pos,ref,alt' (snp) or 'label=chr:start-end' (del)."
                    )
                label, value = bits[0].strip(), bits[1].strip()
                prefix = f"{sample}.{label}"
                if prefix in targets:
                    raise WorkflowError(f"duplicate phasing prefix: {prefix}")
                targets[prefix] = dict(
                    sample=sample,
                    ptype=("snp" if "," in value else "del"),
                    value=value,
                )
        elif ptype in ("snp", "del"):
            if not pval:
                raise WorkflowError(
                    f"'{sample}': phase_type '{ptype}' set but phase_value is empty."
                )
            targets[sample] = dict(sample=sample, ptype=ptype, value=pval)
        elif ptype:
            raise WorkflowError(
                f"'{sample}': phase_type must be snp|del|multi|none (got '{ptype}')."
            )
    return samples, targets


SAMPLES, PHASE_TARGETS = _parse_samplesheet(config["samplesheet"])


# Constrain wildcards to the known literal sets so paths that embed a dotted prefix
# (e.g. results/HOXA_POOL/phasing/HOXA_POOL.HOXA_1_1.*) parse unambiguously.
wildcard_constraints:
    sample="|".join(re.escape(s) for s in SAMPLES) or "_no_sample_",
    prefix="|".join(re.escape(p) for p in PHASE_TARGETS) or "_no_prefix_",


def all_targets():
    """Final outputs: a deduped BAM per sample, plus a phased BAM per phasing target."""
    t = [f"{OUTDIR}/{s}/dedup/{s}.mkdup.bam" for s in SAMPLES]
    for prefix, info in PHASE_TARGETS.items():
        t.append(f"{OUTDIR}/{info['sample']}/phasing/{prefix}.filtered_phased.bam")
    return t
