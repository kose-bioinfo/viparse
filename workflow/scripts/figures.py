"""Figures at 450 dpi, Okabe-Ito palette, Nature column widths.

Trajectories are plotted as folded minor allele frequency, min(f, 1 - f).

Outputs:
    frequency_by_gene.png
    selection_histogram.png
    bottleneck.png
    trajectories.png
"""

import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

log = open(snakemake.log[0], "w")  # noqa: F821
sys.stderr = log

MM = 1 / 25.4
SINGLE, DOUBLE = 89 * MM, 183 * MM
NONSYN, SYN = "#0072B2", "#E69F00"
GENE_ORDER = list(snakemake.config["genes"])  # noqa: F821

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
        "font.size": 6,
        "axes.labelsize": 7,
        "axes.titlesize": 7,
        "xtick.labelsize": 6,
        "ytick.labelsize": 6,
        "legend.fontsize": 6,
        "axes.grid": False,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.5,
        "xtick.major.width": 0.5,
        "ytick.major.width": 0.5,
        "lines.linewidth": 1.0,
        "savefig.dpi": 450,
        "savefig.bbox": "tight",
        "figure.dpi": 450,
    }
)

table = pd.read_table(snakemake.input.table)  # noqa: F821
sites = pd.read_table(snakemake.input.sites)  # noqa: F821
bottleneck = pd.read_table(snakemake.input.bottleneck)  # noqa: F821
changes = pd.read_table(snakemake.input.changes)  # noqa: F821

alias = {name: name for name in GENE_ORDER}
for name, (start, end) in snakemake.config["genes"].items():  # noqa: F821
    alias[f"Gene_{start}_{end}"] = name
table["gene_name"] = table["gene"].map(alias)
batches = sorted(set(table["batch"]))

# ------------------------------------------------- 1. frequency by gene

fig, ax = plt.subplots(figsize=(SINGLE, 55 * MM))
present = [g for g in GENE_ORDER if (table["gene_name"] == g).any()]
data = [100 * table.loc[table["gene_name"] == g, "freq"] for g in present]
ax.boxplot(
    data,
    widths=0.55,
    showfliers=False,
    medianprops={"color": "black", "linewidth": 0.8},
    boxprops={"linewidth": 0.5},
    whiskerprops={"linewidth": 0.5},
    capprops={"linewidth": 0.5},
)
for i, values in enumerate(data, start=1):
    jitter = np.random.default_rng(0).normal(0, 0.06, len(values))
    ax.plot(i + jitter, values, ".", color=NONSYN, markersize=1.6, alpha=0.5, zorder=0)
ax.set_ylabel("Alternate allele frequency (%)")
ax.set_ylim(0, 100)
ax.set_xticks(range(1, len(present) + 1))
ax.set_xticklabels(present, rotation=45, ha="right")
fig.savefig(snakemake.output.by_gene)  # noqa: F821
plt.close(fig)

# ---------------------------------------- 2. non-synonymous vs synonymous

fig, axes = plt.subplots(1, len(batches), figsize=(DOUBLE, 55 * MM), sharey=True)
axes = np.atleast_1d(axes)
bins = np.arange(0, 52, 2.5)
for ax, batch in zip(axes, batches):
    subset = table[(table["batch"] == batch) & (table["freq"] < 0.5)]
    for effect, colour, label in (
        ("missense_variant", NONSYN, "Non-synonymous"),
        ("synonymous_variant", SYN, "Synonymous"),
    ):
        values = 100 * subset.loc[subset["effect"] == effect, "freq"]
        ax.hist(
            values, bins=bins, color=colour, alpha=0.55, label=f"{label} (n={len(values)})"
        )
        if len(values):
            ax.axvline(np.median(values), color=colour, linestyle="--", linewidth=0.8)
    ax.set_title(batch)
    ax.set_xlabel("Minor allele frequency (%)")
    ax.legend(frameon=False, loc="upper right")
axes[0].set_ylabel("Variant observations")
fig.savefig(snakemake.output.histogram)  # noqa: F821
plt.close(fig)

# ----------------------------------------------------- 3. bottleneck size

fig, ax = plt.subplots(figsize=(SINGLE, 50 * MM))
bottleneck = bottleneck.sort_values("nb")
x = np.arange(len(bottleneck))
ax.errorbar(
    x,
    bottleneck["nb"],
    yerr=[bottleneck["nb"] - bottleneck["nb_lower"], bottleneck["nb_upper"] - bottleneck["nb"]],
    fmt="o",
    color=NONSYN,
    markersize=2.5,
    elinewidth=0.6,
    capsize=1.5,
)
pooled = float(np.exp(np.log(bottleneck["nb"]).mean()))
ax.axhline(pooled, color="black", linestyle="--", linewidth=0.6)
ax.annotate(
    f"pooled {pooled:.1f}",
    xy=(len(bottleneck) - 1, pooled),
    xytext=(0, 3),
    textcoords="offset points",
    ha="right",
)
ax.set_xticks(x)
ax.set_xticklabels(bottleneck["participant"], rotation=45, ha="right")
ax.set_ylabel("Founding population size ($N_b$)")
fig.savefig(snakemake.output.bottleneck)  # noqa: F821
plt.close(fig)

# -------------------------------------------------------- 4. trajectories

participants = sorted(set(table.loc[table["day"] > 0, "participant"]))
columns = 4
rows = int(np.ceil(len(participants) / columns)) or 1
fig, axes = plt.subplots(
    rows, columns, figsize=(DOUBLE, 38 * MM * rows), sharex=True, sharey=True
)
axes = np.atleast_1d(axes).ravel()
highlighted = set(zip(changes["participant"], changes["pos"])) if len(changes) else set()

for ax, participant in zip(axes, participants):
    subset = table[table["participant"] == participant]
    for pos, group in subset.groupby("pos"):
        group = group.sort_values("day")
        folded = 100 * np.minimum(group["freq"], 1 - group["freq"])
        if (participant, pos) in highlighted:
            ax.plot(group["day"], folded, "-o", markersize=2, zorder=3)
        else:
            ax.plot(
                group["day"], folded, "-", color="0.75", linewidth=0.5, zorder=1
            )
    ax.axhline(50, color="black", linestyle=":", linewidth=0.5)
    ax.set_title(participant)
    ax.set_ylim(0, 60)
for ax in axes[len(participants) :]:
    ax.set_visible(False)
for ax in axes[-columns:]:
    ax.set_xlabel("Day after challenge")
for ax in axes[::columns]:
    ax.set_ylabel("MAF (%)")
fig.savefig(snakemake.output.trajectories)  # noqa: F821
plt.close(fig)

print("figures written", file=log)
log.close()
