"""Alleles reaching the consensus threshold, and their support in the source sample.

An allele qualifies if it reaches the threshold in a host and was not already the
majority in the source. For those positions the source read count is tested
against the per-base error rate, Bonferroni corrected, and the detection floor is
reported alongside.

Output:
    consensus_allele_changes.tsv
"""

import sys

import pandas as pd
import pysam
from scipy.stats import binomtest

log = open(snakemake.log[0], "w")  # noqa: F821
sys.stderr = log

SOURCE = snakemake.config["source_sample"]  # noqa: F821
THRESHOLD = float(snakemake.params.threshold)  # noqa: F821
ERROR_RATE = float(snakemake.params.error_rate)  # noqa: F821

table = pd.read_table(snakemake.input.table)  # noqa: F821
sites = pd.read_table(snakemake.input.sites).set_index("pos")  # noqa: F821

source_freq = (
    table[table["sample"] == SOURCE].set_index("pos")["freq"].to_dict()
)

# ------------------------------------------------------- candidate changes

recipients = table[table["sample"] != SOURCE]
reached = recipients[recipients["freq"] >= THRESHOLD]
# Not already the majority allele in the source sample.
reached = reached[
    [source_freq.get(p, 0.0) < 0.5 for p in reached["pos"]]
]

records = []
for (participant, pos), group in reached.groupby(["participant", "pos"]):
    all_obs = recipients[
        (recipients["participant"] == participant) & (recipients["pos"] == pos)
    ]
    batches = sorted(set(all_obs["batch"]))
    if len(batches) > 1:
        # Sequenced in both batches: require agreement.
        by_batch = all_obs.groupby("batch")["freq"].max()
        if not (by_batch >= THRESHOLD).all():
            print(
                f"{participant} position {pos}: batches disagree "
                f"({by_batch.to_dict()}); excluded",
                file=log,
            )
            continue
    annotation = sites.loc[pos] if pos in sites.index else {}
    records.append(
        {
            "participant": participant,
            "pos": int(pos),
            "batches": ",".join(batches),
            "gene": annotation.get("gene", ""),
            "effect": annotation.get("effect", ""),
            "aa_change": annotation.get("aa_change", ""),
            "source_freq": source_freq.get(pos, 0.0),
            "max_freq": float(group["freq"].max()),
            "samples_at_or_above_threshold": int(len(group)),
        }
    )

changes = pd.DataFrame(records)
if changes.empty:
    changes.to_csv(snakemake.output[0], sep="\t", index=False)  # noqa: F821
    print("no consensus-allele changes found", file=log)
    log.close()
    raise SystemExit

# -------------------------------------------- source sample read-support test

vcf = pysam.VariantFile(snakemake.input.vcf)  # noqa: F821
support = {}
wanted = set(changes["pos"])
for record in vcf:
    if record.pos not in wanted:
        continue
    call = record.samples[SOURCE]
    ad, depth = call.get("AD"), call.get("DP")
    if ad is None or depth is None:
        continue
    support[record.pos] = (int(ad[1]), int(depth))

changes["source_alt_reads"] = [support.get(p, (0, 0))[0] for p in changes["pos"]]
changes["source_depth"] = [support.get(p, (0, 0))[1] for p in changes["pos"]]

n_tests = len(changes)
changes["p_value"] = [
    binomtest(int(a), int(d), ERROR_RATE, alternative="greater").pvalue if d else 1.0
    for a, d in zip(changes["source_alt_reads"], changes["source_depth"])
]
changes["p_bonferroni"] = (changes["p_value"] * n_tests).clip(upper=1.0)
changes["origin"] = [
    "Detectable in source" if p < 0.05 else "Not detectable in source"
    for p in changes["p_bonferroni"]
]

# Smallest alternate-read count that would clear the corrected threshold.
def floor_reads(depth):
    if not depth:
        return None
    for k in range(1, depth + 1):
        if binomtest(k, depth, ERROR_RATE, alternative="greater").pvalue * n_tests < 0.05:
            return k
    return None


changes["detection_floor_reads"] = changes["source_depth"].apply(floor_reads)
changes["detection_floor_percent"] = 100 * changes["detection_floor_reads"] / changes[
    "source_depth"
].replace(0, pd.NA)

changes = changes.sort_values(["pos", "participant"])
changes.to_csv(snakemake.output[0], sep="\t", index=False, float_format="%.6g")  # noqa: F821

print(f"{len(changes)} consensus-allele changes", file=log)
print(changes.to_string(index=False), file=log)
log.close()
