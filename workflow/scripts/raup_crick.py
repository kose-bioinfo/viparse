"""Raup-Crick dissimilarity with an occupancy-weighted null model, and ordination.

Reported on both the 0 to 1 and the -1 to +1 scale. Within and between host
dissimilarities are compared by Mann-Whitney U. Principal coordinates report
variance explained and negative eigenvalue mass.

Outputs:
    raup_crick_<batch>.tsv
    pcoa_<batch>.tsv
"""

import sys

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

log = open(snakemake.log[0], "w")  # noqa: F821
sys.stderr = log

BATCH = snakemake.wildcards.batch  # noqa: F821
PERMUTATIONS = int(snakemake.params.permutations)  # noqa: F821
rng = np.random.default_rng(1)

table = pd.read_table(snakemake.input.table)  # noqa: F821
table = table[table["batch"] == BATCH]
if table.empty:
    raise ValueError(f"no observations for batch {BATCH!r}")

# ------------------------------------------------- presence/absence matrix

presence = (
    table.assign(present=1)
    .pivot_table(index="sample", columns="pos", values="present", fill_value=0)
    .astype(bool)
)
names = list(presence.index)
matrix = presence.to_numpy()
n_samples, n_sites = matrix.shape
richness = matrix.sum(axis=1)
occupancy = matrix.sum(axis=0).astype(float)
weights = occupancy / occupancy.sum()
print(f"{BATCH}: {n_samples} samples, {n_sites} sites", file=log)

meta = table.drop_duplicates("sample").set_index("sample")

# ------------------------------------------------------------ null model

null_sets = np.empty((PERMUTATIONS, n_samples, n_sites), dtype=bool)
for p in range(PERMUTATIONS):
    for i in range(n_samples):
        chosen = rng.choice(n_sites, size=richness[i], replace=False, p=weights)
        null_sets[p, i, chosen] = True

dissimilarity = np.zeros((n_samples, n_samples))
for i in range(n_samples):
    for j in range(i + 1, n_samples):
        observed = int(np.sum(matrix[i] & matrix[j]))
        null_shared = np.sum(null_sets[:, i, :] & null_sets[:, j, :], axis=1)
        fewer = np.sum(null_shared < observed)
        equal = np.sum(null_shared == observed)
        rc = (fewer + 0.5 * equal) / PERMUTATIONS
        dissimilarity[i, j] = dissimilarity[j, i] = rc

# --------------------------------------------------- within vs between

within, between = [], []
for i in range(n_samples):
    for j in range(i + 1, n_samples):
        same = meta.loc[names[i], "participant"] == meta.loc[names[j], "participant"]
        (within if same else between).append(dissimilarity[i, j])

if within and between:
    p_value = mannwhitneyu(within, between).pvalue
    print(
        f"{BATCH}: within median {np.median(within):.3f} (n={len(within)}), "
        f"between median {np.median(between):.3f} (n={len(between)}), "
        f"Mann-Whitney p = {p_value:.3g}",
        file=log,
    )
else:
    p_value = None
    print(f"{BATCH}: no within-participant pairs; comparison skipped", file=log)

pairs = []
for i in range(n_samples):
    for j in range(i + 1, n_samples):
        a, b = names[i], names[j]
        same = meta.loc[a, "participant"] == meta.loc[b, "participant"]
        rc = dissimilarity[i, j]
        pairs.append(
            {
                "sample_a": a,
                "sample_b": b,
                "raup_crick_0_1": rc,
                "raup_crick_minus1_1": 2 * rc - 1,
                "comparison": "within" if same else "between",
                "day_difference": abs(meta.loc[a, "day"] - meta.loc[b, "day"]),
                "mann_whitney_p": p_value,
            }
        )
long = pd.DataFrame(pairs)
assert len(long) == n_samples * (n_samples - 1) // 2, "pair count does not match"
assert long["raup_crick_0_1"].notna().all(), "missing dissimilarity values"
long.to_csv(snakemake.output.dissimilarity, sep="\t", index=False, float_format="%.6g")  # noqa: F821

# ------------------------------------------------- principal coordinates

centering = np.eye(n_samples) - np.ones((n_samples, n_samples)) / n_samples
gram = -0.5 * centering @ (dissimilarity**2) @ centering
values, vectors = np.linalg.eigh(gram)
order = np.argsort(values)[::-1]
values, vectors = values[order], vectors[:, order]
positive = values[values > 0]

coordinates = vectors[:, :2] * np.sqrt(np.clip(values[:2], 0, None))
ordination = pd.DataFrame(coordinates, index=names, columns=["PCo1", "PCo2"])
ordination["participant"] = meta.loc[names, "participant"].to_numpy()
ordination["day"] = meta.loc[names, "day"].to_numpy()
ordination["pco1_variance_explained"] = positive[0] / positive.sum()
ordination["pco2_variance_explained"] = positive[1] / positive.sum()
ordination["negative_eigenvalue_mass"] = abs(values[values < 0].sum()) / positive.sum()
ordination.index.name = "sample"
ordination.to_csv(snakemake.output.ordination, sep="\t", float_format="%.6g")  # noqa: F821

print(
    f"{BATCH}: PCo1 {100 * positive[0] / positive.sum():.1f}%, "
    f"PCo2 {100 * positive[1] / positive.sum():.1f}%, "
    f"negative eigenvalue mass {100 * abs(values[values < 0].sum()) / positive.sum():.0f}%",
    file=log,
)
log.close()
