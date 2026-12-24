#!/usr/bin/env python3
"""Run the analysis scripts against the planted test frequencies.

Needs no aligner or variant caller. Checks that each script executes and writes
its output.

    python3 test/smoke_test.py
"""

import csv
import runpy
import shutil
import sys
import traceback
from itertools import product
from pathlib import Path
from types import SimpleNamespace

import yaml

ROOT = Path(__file__).resolve().parent.parent
TEST = ROOT / "test"
WORK = TEST / "_smoke"
SCRIPTS = ROOT / "workflow" / "scripts"

_BASES = "TCAG"
_AAS = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODE = {"".join(c): _AAS[i] for i, c in enumerate(product(_BASES, repeat=3))}


class Mock(SimpleNamespace):
    """Stands in for Snakemake's `snakemake` object inside a script."""

    def __getitem__(self, index):
        return self.output[index] if isinstance(index, int) else getattr(self, index)


def read_fasta(path):
    return "".join(
        line.strip() for line in open(path) if not line.startswith(">")
    ).upper()


def annotate(reference, genes, offset, pos, ref_base, alt_base):
    """Classify a substitution the way SnpEff would, for the synthetic reference."""
    for name, (start, end) in genes.items():
        if not start <= pos <= end:
            continue
        begin = start + offset - 1
        k = (pos - 1 - begin) // 3
        codon_start = begin + 3 * k
        codon = reference[codon_start : codon_start + 3]
        i = (pos - 1) - codon_start
        mutant = codon[:i] + alt_base + codon[i + 1 :]
        if len(codon) < 3 or any(b not in "ACGT" for b in codon + mutant):
            return "intergenic_region", "", "", None
        same = CODE[codon] == CODE[mutant]
        effect = "synonymous_variant" if same else "missense_variant"
        residue = k + 1
        aa = "" if same else f"p.{CODE[codon]}{residue}{CODE[mutant]}"
        return effect, name, aa, residue
    return "intergenic_region", "", "", None


def build_tables(config):
    """Turn the planted frequencies into the table variant_table.py would emit."""
    reference = read_fasta(ROOT / config["reference"]["fasta"])
    genes = config["genes"]
    offset = config["analysis"]["frame_offset"]
    meta = {
        row["sample"]: row
        for row in csv.DictReader(open(ROOT / config["samples"]), delimiter="\t")
    }
    depth = 700

    rows, sites = [], {}
    for r in csv.DictReader(open(TEST / "expected_variants.tsv"), delimiter="\t"):
        pos, freq = int(r["pos"]), float(r["expected_freq"])
        if freq < config["variant_calling"]["min_maf"]:
            continue
        effect, gene, aa, residue = annotate(
            reference, genes, offset, pos, r["ref"], r["alt"]
        )
        m = meta[r["sample"]]
        alt_reads = round(freq * depth)
        rows.append(
            {
                "sample": r["sample"],
                "participant": m["participant"],
                "day": m["day"],
                "batch": m["batch"],
                "pos": pos,
                "ref": r["ref"],
                "alt": r["alt"],
                "ad_ref": depth - alt_reads,
                "ad_alt": alt_reads,
                "depth": depth,
                "freq": freq,
                "maf": min(freq, 1 - freq),
                "effect": effect,
                "gene": gene,
            }
        )
        sites[pos] = {
            "pos": pos,
            "ref": r["ref"],
            "alt": r["alt"],
            "effect": effect,
            "gene": gene,
            "aa_change": aa,
            "residue": residue if residue is not None else "",
        }

    WORK.mkdir(parents=True, exist_ok=True)
    table_path, sites_path = WORK / "variant_table.tsv", WORK / "site_annotations.tsv"
    for path, data, fields in (
        (table_path, rows, list(rows[0])),
        (sites_path, sorted(sites.values(), key=lambda s: s["pos"]), list(next(iter(sites.values())))),
    ):
        with open(path, "w", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=fields, delimiter="\t")
            writer.writeheader()
            writer.writerows(data)
    print(f"  built {len(rows)} observations over {len(sites)} positions")
    return table_path, sites_path


def run(script, mock):
    path = SCRIPTS / script
    runpy.run_path(str(path), init_globals={"snakemake": mock})


def main():
    config = yaml.safe_load(open(TEST / "config.yaml"))
    import os

    os.chdir(ROOT)

    if WORK.exists():
        shutil.rmtree(WORK)
    WORK.mkdir(parents=True)
    (WORK / "logs").mkdir()

    print("building input tables from the planted frequencies")
    table, sites = build_tables(config)

    checks = []

    def attempt(name, fn):
        try:
            fn()
            print(f"  PASS  {name}")
            checks.append(True)
        except Exception:
            print(f"  FAIL  {name}")
            traceback.print_exc()
            checks.append(False)

    print("\nrunning analysis scripts")

    attempt(
        "selection.py",
        lambda: run(
            "selection.py",
            Mock(
                input=Mock(table=str(table), sites=str(sites), ref=config["reference"]["fasta"]),
                output=Mock(
                    per_gene=str(WORK / "per_gene_selection.tsv"),
                    genome=str(WORK / "genome_selection.tsv"),
                ),
                config=config,
                log=[str(WORK / "logs" / "selection.log")],
            ),
        ),
    )

    attempt(
        "regions_of_interest.py",
        lambda: run(
            "regions_of_interest.py",
            Mock(
                input=Mock(sites=str(sites), ref=config["reference"]["fasta"]),
                output=[str(WORK / "regions_of_interest.tsv")],
                config=config,
                log=[str(WORK / "logs" / "regions_of_interest.log")],
            ),
        ),
    )

    attempt(
        "bottleneck.py",
        lambda: run(
            "bottleneck.py",
            Mock(
                input=Mock(table=str(table)),
                output=Mock(table=str(WORK / "bottleneck.tsv")),
                config=config,
                log=[str(WORK / "logs" / "bottleneck.log")],
            ),
        ),
    )

    attempt(
        "raup_crick.py",
        lambda: run(
            "raup_crick.py",
            Mock(
                input=Mock(table=str(table)),
                output=Mock(
                    dissimilarity=str(WORK / "raup_crick_B1.tsv"),
                    ordination=str(WORK / "pcoa_B1.tsv"),
                ),
                params=Mock(permutations=config["analysis"]["raup_crick_permutations"]),
                wildcards=Mock(batch="B1"),
                config=config,
                log=[str(WORK / "logs" / "raup_crick.log")],
            ),
        ),
    )

    # Stand-in for consensus_changes.py, which needs a real VCF.
    changes = WORK / "consensus_allele_changes.tsv"
    with open(changes, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t")
        writer.writerow(["participant", "pos", "gene", "effect", "max_freq"])
        writer.writerow(["host1", 733, "gene1", "missense_variant", 0.78])
        writer.writerow(["host2", 1450, "gene2", "missense_variant", 0.62])

    attempt(
        "figures.py",
        lambda: run(
            "figures.py",
            Mock(
                input=Mock(
                    table=str(table),
                    sites=str(sites),
                    bottleneck=str(WORK / "bottleneck.tsv"),
                    changes=str(changes),
                ),
                output=Mock(
                    by_gene=str(WORK / "frequency_by_gene.png"),
                    histogram=str(WORK / "selection_histogram.png"),
                    bottleneck=str(WORK / "bottleneck.png"),
                    trajectories=str(WORK / "trajectories.png"),
                ),
                config=config,
                log=[str(WORK / "logs" / "figures.log")],
            ),
        ),
    )

    print("\nchecking outputs")
    for name in ("per_gene_selection.tsv", "genome_selection.tsv", "regions_of_interest.tsv",
                 "bottleneck.tsv", "raup_crick_B1.tsv", "pcoa_B1.tsv",
                 "frequency_by_gene.png", "selection_histogram.png",
                 "bottleneck.png", "trajectories.png"):
        path = WORK / name
        ok = path.exists() and path.stat().st_size > 0
        print(f"  {'PASS' if ok else 'FAIL'}  {name}")
        checks.append(ok)

    print(f"\noutputs written to {WORK.relative_to(ROOT)}")
    failed = checks.count(False)
    print("all checks passed" if not failed else f"{failed} check(s) failed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
