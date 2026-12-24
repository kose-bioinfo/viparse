"""Test named residue regions within one gene for excess non-synonymous change.

Regions are read from the regions_of_interest block of the config. Each grouping
is tested against the fraction of the protein it spans, by exact binomial test.
Writes an empty table when no regions are configured.

Output:
    regions_of_interest.tsv
"""

import sys

import pandas as pd
from scipy.stats import binomtest

log = open(snakemake.log[0], "w")  # noqa: F821
sys.stderr = log

config = snakemake.config  # noqa: F821
spec = config.get("regions_of_interest") or {}

COLUMNS = [
    "gene",
    "grouping",
    "residues_covered",
    "protein_residues",
    "fraction_of_protein",
    "nonsynonymous_total",
    "nonsynonymous_in_regions",
    "expected_in_regions",
    "p_value",
    "synonymous_in_regions",
]

if not spec or not spec.get("groupings"):
    pd.DataFrame(columns=COLUMNS).to_csv(
        snakemake.output[0], sep="\t", index=False  # noqa: F821
    )
    print("no regions_of_interest configured; nothing to test", file=log)
    log.close()
    raise SystemExit

GENE = spec["gene"]
GROUPINGS = spec["groupings"]
OFFSET = int(config["analysis"]["frame_offset"])

if GENE not in config["genes"]:
    raise KeyError(
        f"regions_of_interest.gene is {GENE!r}, which is not in the genes block"
    )

START, END = config["genes"][GENE]
RESIDUES = (END - START + 1) // 3 - 1  # less the stop codon

# --------------------------------------------------------------------- inputs

sites = pd.read_table(snakemake.input.sites)  # noqa: F821
# SnpEff reports the gene by name or as Gene_<start>_<end>.
alias = {GENE: GENE, f"Gene_{START}_{END}": GENE}
gene_sites = sites[sites["gene"].map(alias).eq(GENE)].copy()

if gene_sites.empty:
    pd.DataFrame(columns=COLUMNS).to_csv(
        snakemake.output[0], sep="\t", index=False  # noqa: F821
    )
    print(f"no variants in {GENE}; nothing to test", file=log)
    log.close()
    raise SystemExit

# Residue from the protein consequence, else derived from the position.
derived = ((gene_sites["pos"] - 1) - (START + OFFSET - 1)) // 3 + 1
gene_sites["residue"] = gene_sites["residue"].fillna(derived).astype("Int64")

nonsyn = gene_sites[gene_sites["effect"] == "missense_variant"]
syn = gene_sites[gene_sites["effect"] == "synonymous_variant"]


def in_any(residue, spans):
    return any(a <= residue <= b for a, b in spans)


def which_groupings(residue):
    return ",".join(
        name
        for name, spans in GROUPINGS.items()
        if in_any(residue, [tuple(s) for s in spans])
    )


detail = nonsyn[["pos", "residue", "aa_change"]].copy()
detail["region"] = detail["residue"].apply(
    lambda r: which_groupings(int(r)) if pd.notna(r) else ""
)
print(f"non-synonymous sites in {GENE}:", file=log)
print(detail.to_string(index=False), file=log)

# -------------------------------------------------------------------- testing

records = []
total = len(nonsyn)
for name, raw_spans in GROUPINGS.items():
    spans = [tuple(s) for s in raw_spans]
    covered = sum(b - a + 1 for a, b in spans)
    share = covered / RESIDUES
    observed = sum(1 for r in nonsyn["residue"].dropna() if in_any(int(r), spans))
    records.append(
        {
            "gene": GENE,
            "grouping": name,
            "residues_covered": covered,
            "protein_residues": RESIDUES,
            "fraction_of_protein": share,
            "nonsynonymous_total": total,
            "nonsynonymous_in_regions": observed,
            "expected_in_regions": total * share,
            "p_value": binomtest(observed, total, share).pvalue if total else None,
            "synonymous_in_regions": sum(
                1 for r in syn["residue"].dropna() if in_any(int(r), spans)
            ),
        }
    )

result = pd.DataFrame(records, columns=COLUMNS)
result.to_csv(snakemake.output[0], sep="\t", index=False, float_format="%.6g")  # noqa: F821

print(result.to_string(index=False), file=log)
log.close()
