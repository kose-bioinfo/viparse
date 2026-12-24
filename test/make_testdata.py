#!/usr/bin/env python3
"""Generate the synthetic test dataset.

All output is simulated. Writes a short reference with two reading frames, paired
reads for a source population and two hosts sampled twice each, and the variant
frequencies planted at each position.

    python3 test/make_testdata.py
"""

import argparse
import gzip
import random
from pathlib import Path

BASES = "ACGT"
STOPS = {"TAA", "TAG", "TGA"}

REFERENCE_LENGTH = 2400
GENES = {"gene1": (101, 1000), "gene2": (1201, 2100)}

# position -> {sample: alternate allele frequency}
PLANTED = {
    400: {"source": 0.55, "host1_d05": 0.20, "host1_d10": 0.14, "host2_d05": 0.24, "host2_d10": 0.11},
    733: {"source": 0.018, "host1_d05": 0.42, "host1_d10": 0.78},
    905: {"source": 0.07, "host1_d05": 0.09, "host1_d10": 0.08, "host2_d05": 0.11, "host2_d10": 0.10},
    1450: {"host2_d05": 0.31, "host2_d10": 0.62},
    1150: {"source": 0.30, "host1_d05": 0.12, "host2_d05": 0.15, "host2_d10": 0.09},
    1602: {"source": 0.25, "host1_d05": 0.21, "host1_d10": 0.19, "host2_d10": 0.17},
}

SAMPLES = ["source", "host1_d05", "host1_d10", "host2_d05", "host2_d10"]

READ_LENGTH = 150
FRAGMENT = 300
TARGET_DEPTH = 700
ERROR_RATE = 0.001
SEED = 20261223


def build_reference(rng):
    """Random sequence with two stop-free in-frame ORFs."""
    seq = [rng.choice(BASES) for _ in range(REFERENCE_LENGTH)]
    for start, end in GENES.values():
        seq[start - 1 : start + 2] = list("ATG")
        for p in range(start + 2, end - 2, 3):
            while True:
                codon = "".join(rng.choice(BASES) for _ in range(3))
                if codon not in STOPS:
                    break
            seq[p : p + 3] = list(codon)
        seq[end - 3 : end] = list("TAA")
    return "".join(seq)


def pick_alt(reference, pos, rng):
    ref_base = reference[pos - 1]
    return rng.choice([b for b in BASES if b != ref_base])


def write_fastq(path, records):
    with gzip.open(path, "wt", compresslevel=6) as fh:
        for name, seq, qual in records:
            fh.write(f"@{name}\n{seq}\n+\n{qual}\n")


def simulate(sample, reference, alt_alleles, rng):
    """Emit read pairs tiled across the reference at roughly TARGET_DEPTH."""
    n_pairs = REFERENCE_LENGTH * TARGET_DEPTH // (2 * READ_LENGTH)
    r1, r2 = [], []
    quality = "I" * READ_LENGTH  # Q40
    span = REFERENCE_LENGTH - FRAGMENT
    for i in range(n_pairs):
        start = rng.randrange(span)
        fragment = list(reference[start : start + FRAGMENT])
        for pos, freq_by_sample in PLANTED.items():
            freq = freq_by_sample.get(sample, 0.0)
            offset = pos - 1 - start
            if 0 <= offset < FRAGMENT and rng.random() < freq:
                fragment[offset] = alt_alleles[pos]
        for j in range(FRAGMENT):
            if rng.random() < ERROR_RATE:
                fragment[j] = rng.choice([b for b in BASES if b != fragment[j]])
        molecule = "".join(fragment)
        forward = molecule[:READ_LENGTH]
        reverse = molecule[-READ_LENGTH:][::-1].translate(
            str.maketrans("ACGT", "TGCA")
        )
        name = f"{sample}:{i}"
        r1.append((f"{name}/1", forward, quality))
        r2.append((f"{name}/2", reverse, quality))
    return r1, r2


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--outdir", default=Path(__file__).parent, type=Path, help="test directory"
    )
    args = parser.parse_args()

    rng = random.Random(SEED)
    outdir = args.outdir
    (outdir / "data").mkdir(parents=True, exist_ok=True)
    (outdir / "reference").mkdir(parents=True, exist_ok=True)

    reference = build_reference(rng)
    alt_alleles = {pos: pick_alt(reference, pos, rng) for pos in PLANTED}

    # Reference FASTA
    with open(outdir / "reference" / "virus_reference.fasta", "w") as fh:
        fh.write(">virus_reference synthetic test reference\n")
        for i in range(0, len(reference), 60):
            fh.write(reference[i : i + 60] + "\n")

    # Minimal GFF3, enough for SnpEff to build a database
    with open(outdir / "reference" / "virus_reference.gff", "w") as fh:
        fh.write("##gff-version 3\n")
        fh.write(f"##sequence-region virus_reference 1 {REFERENCE_LENGTH}\n")
        for name, (start, end) in GENES.items():
            fh.write(
                f"virus_reference\ttest\tgene\t{start}\t{end}\t.\t+\t.\tID=gene-{name};Name={name}\n"
            )
            fh.write(
                f"virus_reference\ttest\tmRNA\t{start}\t{end}\t.\t+\t.\tID=rna-{name};Parent=gene-{name}\n"
            )
            fh.write(
                f"virus_reference\ttest\tCDS\t{start}\t{end}\t.\t+\t0\tID=cds-{name};Parent=rna-{name}\n"
            )
        fh.write("##FASTA\n")
        fh.write(">virus_reference\n")
        for i in range(0, len(reference), 60):
            fh.write(reference[i : i + 60] + "\n")

    # Reads
    for sample in SAMPLES:
        r1, r2 = simulate(sample, reference, alt_alleles, rng)
        write_fastq(outdir / "data" / f"{sample}_R1.fastq.gz", r1)
        write_fastq(outdir / "data" / f"{sample}_R2.fastq.gz", r2)
        print(f"{sample}: {len(r1)} read pairs")

    with open(outdir / "expected_variants.tsv", "w") as fh:
        fh.write("pos\tref\talt\tsample\texpected_freq\n")
        for pos in sorted(PLANTED):
            for sample in SAMPLES:
                freq = PLANTED[pos].get(sample)
                if freq:
                    fh.write(
                        f"{pos}\t{reference[pos - 1]}\t{alt_alleles[pos]}\t{sample}\t{freq}\n"
                    )

    print(f"reference: {REFERENCE_LENGTH} bp, genes {GENES}")
    print(f"planted {len(PLANTED)} variant positions across {len(SAMPLES)} samples")


if __name__ == "__main__":
    main()
