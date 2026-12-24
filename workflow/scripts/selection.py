"""dN/dS and non-synonymous density, genome wide and per gene.

dN/dS uses Nei-Gojobori site counting, with no correction for multiple hits. The
density test compares each gene's non-synonymous count against its share of the
coding genome. Both are exact binomial tests, Bonferroni corrected across genes.

Outputs:
    per_gene_selection.tsv
    genome_selection.tsv
"""

import sys
from itertools import product

import pandas as pd
from scipy.stats import binomtest

log = open(snakemake.log[0], "w")  # noqa: F821
sys.stderr = log

GENES = snakemake.config["genes"]  # noqa: F821
OFFSET = int(snakemake.config["analysis"]["frame_offset"])  # noqa: F821

# ------------------------------------------------------------- genetic code

_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = {
    "".join(c): _AAS[i] for i, c in enumerate(product(_BASES, repeat=3))
}


def site_counts(codon):
    """Nei-Gojobori non-synonymous and synonymous site counts for one codon."""
    n = s = 0.0
    for i in range(3):
        for base in "ACGT":
            if base == codon[i]:
                continue
            mutant = codon[:i] + base + codon[i + 1 :]
            if CODE[mutant] == CODE[codon]:
                s += 1 / 3
            else:
                n += 1 / 3
    return n, s


# -------------------------------------------------------------------- inputs


def read_fasta(path):
    seq = []
    with open(path) as fh:
        for line in fh:
            if not line.startswith(">"):
                seq.append(line.strip())
    return "".join(seq).upper()


reference = read_fasta(snakemake.input.ref)  # noqa: F821
sites = pd.read_table(snakemake.input.sites)  # noqa: F821

# SnpEff reports the gene by name or as Gene_<start>_<end>.
alias = {}
for name, (start, end) in GENES.items():
    alias[name] = name
    alias[f"Gene_{start}_{end}"] = name
sites["gene_name"] = sites["gene"].map(alias)

observed = (
    sites[sites["effect"].isin(["missense_variant", "synonymous_variant"])]
    .groupby(["gene_name", "effect"])
    .size()
    .unstack(fill_value=0)
)
for column in ("missense_variant", "synonymous_variant"):
    if column not in observed:
        observed[column] = 0

# ---------------------------------------------------------------- site counts

records = []
for name, (start, end) in GENES.items():
    begin = start + OFFSET - 1  # 0-based index of the first base of codon 1
    n_sites = s_sites = 0.0
    codons = skipped = 0
    for p in range(begin, end + OFFSET - 1, 3):
        codon = reference[p : p + 3]
        if len(codon) < 3:
            break
        if any(base not in "ACGT" for base in codon):
            skipped += 1  # ambiguous base in the reference; cannot be counted
            continue
        n, s = site_counts(codon)
        n_sites += n
        s_sites += s
        codons += 1
    records.append(
        {
            "gene": name,
            "cds_length": end - start + 1,
            "codons_counted": codons,
            "codons_skipped": skipped,
            "n_sites": n_sites,
            "s_sites": s_sites,
            "nonsynonymous": int(observed["missense_variant"].get(name, 0)),
            "synonymous": int(observed["synonymous_variant"].get(name, 0)),
        }
    )

per_gene = pd.DataFrame(records)

# ------------------------------------------------------------- per-gene tests

total_nonsyn = per_gene["nonsynonymous"].sum()
total_cds = per_gene["cds_length"].sum()
n_tests = len(per_gene)
bonferroni = 0.05 / n_tests


def dnds_row(row):
    n, s = row["nonsynonymous"], row["synonymous"]
    expected_fraction = row["n_sites"] / (row["n_sites"] + row["s_sites"])
    if n + s == 0:
        return pd.Series({"dnds": None, "p_dnds": None, "expected_nonsyn_fraction": expected_fraction})
    ratio = (
        (n / row["n_sites"]) / (s / row["s_sites"]) if s and row["s_sites"] else None
    )
    return pd.Series(
        {
            "dnds": ratio,
            "p_dnds": binomtest(n, n + s, expected_fraction).pvalue,
            "expected_nonsyn_fraction": expected_fraction,
        }
    )


def density_row(row):
    share = row["cds_length"] / total_cds
    expected = total_nonsyn * share
    return pd.Series(
        {
            "nonsyn_per_kb": 1000 * row["nonsynonymous"] / row["cds_length"],
            "expected_nonsyn": expected,
            "observed_over_expected": row["nonsynonymous"] / expected if expected else None,
            "p_density": binomtest(int(row["nonsynonymous"]), int(total_nonsyn), share).pvalue,
        }
    )


per_gene = pd.concat(
    [per_gene, per_gene.apply(dnds_row, axis=1), per_gene.apply(density_row, axis=1)],
    axis=1,
)
per_gene["significant_dnds"] = per_gene["p_dnds"] < bonferroni
per_gene["significant_density"] = per_gene["p_density"] < bonferroni
per_gene = per_gene.sort_values("cds_length", ascending=False)

# ---------------------------------------------------------------- genome-wide

genome_n = per_gene["n_sites"].sum()
genome_s = per_gene["s_sites"].sum()
obs_n = int(per_gene["nonsynonymous"].sum())
obs_s = int(per_gene["synonymous"].sum())
fraction = genome_n / (genome_n + genome_s)

genome = pd.DataFrame(
    [
        {
            "n_sites": genome_n,
            "s_sites": genome_s,
            "nonsynonymous": obs_n,
            "synonymous": obs_s,
            "expected_nonsyn_fraction": fraction,
            "observed_nonsyn_fraction": obs_n / (obs_n + obs_s),
            "dnds": (obs_n / genome_n) / (obs_s / genome_s),
            "p_value": binomtest(obs_n, obs_n + obs_s, fraction).pvalue,
            "bonferroni_threshold": bonferroni,
        }
    ]
)

per_gene.to_csv(snakemake.output.per_gene, sep="\t", index=False, float_format="%.6g")  # noqa: F821
genome.to_csv(snakemake.output.genome, sep="\t", index=False, float_format="%.6g")  # noqa: F821

print(genome.to_string(index=False), file=log)
print(per_gene.to_string(index=False), file=log)
log.close()
