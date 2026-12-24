"""Flatten the annotated VCF into one row per sample and position.

Applies the frequency and depth thresholds, drops excluded positions and joins
the sample metadata.

Outputs:
    variant_table.tsv       one row per sample and position
    site_annotations.tsv    one row per retained position
"""

import gzip
import re
import sys

import pandas as pd
import pysam

log = open(snakemake.log[0], "w")  # noqa: F821
sys.stderr = log

MIN_MAF = float(snakemake.params.min_maf)  # noqa: F821
MIN_DEPTH = int(snakemake.params.min_depth)  # noqa: F821

# ------------------------------------------------------------------ exclusions

excluded = set()
try:
    opener = gzip.open if str(snakemake.input.excluded).endswith(".gz") else open  # noqa: F821
    with opener(snakemake.input.excluded, "rt") as fh:  # noqa: F821
        for line in fh:
            line = line.split("#")[0].strip()
            if line:
                excluded.add(int(line))
except FileNotFoundError:
    print("no exclusion file found; keeping all positions", file=log)
print(f"excluding {len(excluded)} positions", file=log)

# --------------------------------------------------------------------- samples

meta = pd.read_table(snakemake.input.samples, dtype=str, comment="#")  # noqa: F821
meta["day"] = pd.to_numeric(meta["day"], errors="coerce")
meta = meta.set_index("sample")

# ------------------------------------------------------------------- VCF parse

# SnpEff ANN is pipe-delimited and ordered by impact; take the first.
ANN_EFFECT, ANN_GENE, ANN_HGVS_P = 1, 3, 10


def parse_ann(record):
    ann = record.info.get("ANN")
    if not ann:
        return "intergenic_region", "", ""
    fields = ann[0].split("|")

    def get(i):
        return fields[i] if len(fields) > i else ""

    return get(ANN_EFFECT).split("&")[0], get(ANN_GENE), get(ANN_HGVS_P)


def residue_of(hgvs_p):
    """p.Ala133Thr -> 133. Returns None when there is no protein consequence."""
    m = re.search(r"p\.[A-Za-z]{3}(\d+)", hgvs_p or "")
    return int(m.group(1)) if m else None


rows = []
sites = {}
vcf = pysam.VariantFile(snakemake.input.vcf)  # noqa: F821

for record in vcf:
    if record.pos in excluded:
        continue
    if len(record.alts or ()) != 1:
        # Multiallelic sites are not handled. Split them upstream.
        print(f"skipping multiallelic position {record.pos}", file=log)
        continue
    alt = record.alts[0]
    if len(record.ref) != 1 or len(alt) != 1:
        continue  # SNVs only

    effect, gene, hgvs_p = parse_ann(record)

    kept_any = False
    for name, call in record.samples.items():
        ad = call.get("AD")
        depth = call.get("DP")
        if ad is None or depth is None or depth < MIN_DEPTH:
            continue
        ad_ref, ad_alt = int(ad[0]), int(ad[1])
        total = ad_ref + ad_alt
        if total == 0:
            continue
        freq = ad_alt / total
        maf = min(freq, 1.0 - freq)
        if maf < MIN_MAF:
            continue
        if name not in meta.index:
            raise KeyError(f"sample {name!r} in VCF is absent from the sample sheet")
        m = meta.loc[name]
        rows.append(
            {
                "sample": name,
                "participant": m["participant"],
                "day": m["day"],
                "batch": m["batch"],
                "pos": record.pos,
                "ref": record.ref,
                "alt": alt,
                "ad_ref": ad_ref,
                "ad_alt": ad_alt,
                "depth": int(depth),
                "freq": freq,
                "maf": maf,
                "effect": effect,
                "gene": gene,
            }
        )
        kept_any = True

    if kept_any:
        sites[record.pos] = {
            "pos": record.pos,
            "ref": record.ref,
            "alt": alt,
            "effect": effect,
            "gene": gene,
            "aa_change": hgvs_p,
            "residue": residue_of(hgvs_p),
        }

table = pd.DataFrame(rows).sort_values(["batch", "participant", "day", "pos"])
annotations = pd.DataFrame(sites.values()).sort_values("pos")

table.to_csv(snakemake.output.table, sep="\t", index=False)  # noqa: F821
annotations.to_csv(snakemake.output.sites, sep="\t", index=False)  # noqa: F821

print(
    f"{len(annotations)} positions retained, {len(table)} sample-position observations",
    file=log,
)
log.close()
