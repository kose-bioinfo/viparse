"""Founding population size per host, by beta-binomial maximum likelihood.

Follows Sobel Leonard et al. (2017). The likelihood is profiled over integer Nb
and reported with a two log-likelihood unit interval. Sites are conditioned on
being callable, so the frequency threshold does not bias the estimate.

Output:
    bottleneck.tsv
"""

import sys

import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.stats import binom, betabinom

log = open(snakemake.log[0], "w")  # noqa: F821
sys.stderr = log

SOURCE = snakemake.config["source_sample"]  # noqa: F821
MIN_MAF = float(snakemake.config["variant_calling"]["min_maf"])  # noqa: F821
NB_MAX = 200
# Overdispersion. 0 reduces to binomial sequencing noise.
RHO = 0.01

table = pd.read_table(snakemake.input.table)  # noqa: F821

# --------------------------------------------------------- source sample frequencies

source = table[table["sample"] == SOURCE].set_index("pos")
if source.empty:
    raise ValueError(f"no variants called in the source sample {SOURCE!r}")
donor_freq = source["freq"].to_dict()
print(f"{len(donor_freq)} polymorphic sites in the source sample", file=log)


def beta_params(mean, rho):
    """Beta parameters for a given mean and overdispersion, guarded at the edges."""
    eps = 1e-9
    mean = min(max(mean, eps), 1 - eps)
    if rho <= 0:
        precision = 1e9
    else:
        precision = 1.0 / rho - 1.0
    return mean * precision, (1.0 - mean) * precision


def site_loglik(nb, nu, alt, total):
    """log P(alt reads | Nb), marginalising over the number of founding variants."""
    k = np.arange(nb + 1)
    log_found = binom.logpmf(k, nb, nu)
    terms = np.empty_like(log_found)
    for i, ki in enumerate(k):
        a, b = beta_params(ki / nb, RHO)
        terms[i] = betabinom.logpmf(alt, total, a, b)
    return logsumexp(log_found + terms)


def detection_logprob(nb, nu, total):
    """log P(the variant would have been called at all | Nb), for conditioning."""
    k = np.arange(nb + 1)
    log_found = binom.logpmf(k, nb, nu)
    floor = int(np.ceil(MIN_MAF * total))
    terms = np.empty_like(log_found)
    for i, ki in enumerate(k):
        a, b = beta_params(ki / nb, RHO)
        # P(alt >= floor)
        terms[i] = np.log(max(betabinom.sf(floor - 1, total, a, b), 1e-300))
    return logsumexp(log_found + terms)


# ----------------------------------------------------------------- estimation

records = []
for participant, group in table.groupby("participant"):
    if participant == source["participant"].iloc[0]:
        continue
    # Earliest sequenced sample for this host.
    first_day = group["day"].min()
    obs = group[group["day"] == first_day]
    obs = obs[obs["pos"].isin(donor_freq)]
    if len(obs) < 2:
        print(f"{participant}: too few shared sites to estimate Nb", file=log)
        continue

    nbs = np.arange(1, NB_MAX + 1)
    profile = np.empty(len(nbs))
    for j, nb in enumerate(nbs):
        total_ll = 0.0
        for _, row in obs.iterrows():
            nu = donor_freq[row["pos"]]
            total_ll += site_loglik(nb, nu, int(row["ad_alt"]), int(row["depth"]))
            total_ll -= detection_logprob(nb, nu, int(row["depth"]))
        profile[j] = total_ll

    best = int(nbs[np.argmax(profile)])
    within = nbs[profile >= profile.max() - 2.0]
    records.append(
        {
            "participant": participant,
            "batch": obs["batch"].iloc[0],
            "day": first_day,
            "sites_used": len(obs),
            "nb": best,
            "nb_lower": int(within.min()),
            "nb_upper": int(within.max()),
            "log_likelihood": profile.max(),
        }
    )
    print(f"{participant}: Nb = {best} [{within.min()}, {within.max()}]", file=log)

result = pd.DataFrame(records).sort_values("participant")

# Pooled estimate, as the geometric mean across hosts.
if not result.empty:
    result.attrs["pooled"] = float(np.exp(np.log(result["nb"]).mean()))
    print(f"pooled (geometric mean) Nb = {result.attrs['pooled']:.2f}", file=log)

result.to_csv(snakemake.output.table, sep="\t", index=False, float_format="%.6g")  # noqa: F821
log.close()
