# Synthetic test data

**Everything in this directory is simulated. None of it is real sequence data, and
none of it came from any patient, participant or clinical study.**

It exists so that the workflow can be run end to end by anyone who clones the
repository, without access to real data and without a cluster.

## What is here

| File | What it is |
|---|---|
| `make_testdata.py` | Generates everything below. Fixed seed, so it reproduces exactly |
| `reference/virus_reference.fasta` | 2,400 bp of random sequence with two stop-free reading frames inserted |
| `reference/virus_reference.gff` | A minimal annotation for those two frames, enough for SnpEff |
| `data/*.fastq.gz` | Simulated paired reads for one source population and two hosts sampled twice each, at roughly 700x |
| `expected_variants.tsv` | The variants that were planted, and at what frequency |
| `config.yaml`, `samples.tsv` | A config mirroring the real one, pointing at the above |
| `smoke_test.py` | Runs the analysis scripts without needing an aligner or caller |

The reference is random bases. It is not derived from any organism, it will not
align to anything real, and the two "genes" are named `gene1` and `gene2` precisely
so that nobody mistakes them for biology.

## What was planted

Six positions carry variants, chosen to exercise the cases that matter:

- one inherited from the source at intermediate frequency and falling in both hosts
- one low in the source at 1.8%, rising to 78% in one host, which is the
  consensus-allele-change case
- one absent from the source entirely, rising in the second host only
- one in the intergenic region
- two at low frequency throughout

`expected_variants.tsv` gives the exact figures.

## Using it

```bash
# Analysis scripts only, no aligner needed, a few seconds
python3 test/smoke_test.py

# The whole workflow
snakemake --snakefile workflow/Snakefile --configfile test/config.yaml \
          --use-conda --cores 4
```

Then compare `results/tables/variant_table.tsv` against `expected_variants.tsv`.
The frequencies should agree to within about five percentage points, which is
sampling noise at this depth.

## Two things it does not prove

The founding population sizes it produces are meaningless, because the simulation
does not model a bottleneck. The test confirms the script runs and writes a sane
table, nothing more.

The smoke test does not exercise the alignment or variant-calling rules, which need
the real tools installed. Running the full workflow above does.
