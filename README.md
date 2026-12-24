# viparse: Sifting Viral Reads into Within-Host Variation

<!-- Badges -->
[![Snakemake](https://img.shields.io/badge/snakemake-%E2%89%A58.0-brightgreen?style=flat-square)](https://snakemake.github.io)
[![Language](https://img.shields.io/badge/language-Python-yellow?style=flat-square)]()
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)
[![Release](https://img.shields.io/github/v/release/kose-bioinfo/viparse?style=flat-square)](https://github.com/kose-bioinfo/viparse/releases)
[![Tests](https://img.shields.io/badge/tests-synthetic%20dataset%20included-brightgreen?style=flat-square)](test/)
---

<table border="0">
<tr>
<td width="90" valign="middle"><img src="https://raw.githubusercontent.com/kose-bioinfo/viparse/main/docs/logo.svg" alt="viparse logo" width="76"></td>
<td valign="middle"><strong>viparse</strong> is a Snakemake workflow for calling variants from deep-sequenced viral whole genomes and quantifying within-host diversity and selection. It takes paired FASTQ files and a reference, and returns an annotated variant table, selection statistics, founding population sizes, community-structure statistics and figures.</td>
</tr>
</table>

Organism-agnostic. The reference, gene coordinates, thresholds and regions of interest all come from the config, so pointing it at a different virus is an edit to `config/config.yaml` rather than to the code. It suits any design with serially sampled hosts, and gains the founding-population and source-attribution analyses when a source population has also been sequenced: the inoculum of a challenge study, the donor of a transmission pair, or the earliest sample in a series.

---

## Overview

viparse implements:

- Adapter and quality trimming, BWA-MEM alignment and duplicate marking
- A single joint pileup across all samples, so every position is reported in every sample
- Variant calling and SnpEff annotation at configurable frequency and depth thresholds
- dN/dS by Nei-Gojobori site counting, genome-wide and per gene
- A per-gene density test, asking whether a gene carries more non-synonymous change than its length predicts
- An optional test for enrichment at named regions within a chosen gene: epitopes, an active site, a binding pocket
- Founding population size per host, by beta-binomial maximum likelihood
- Consensus-allele changes, with an explicit detection floor in the source population
- Raup-Crick dissimilarity with an occupancy-weighted null model, and principal coordinates
- Publication-ready figures in a colourblind-safe palette

---

## Workflow

![Rule graph](docs/rulegraph.png)

| Output | What it answers |
|---|---|
| `variant_table.tsv` | Every variant observation, thresholds applied once, metadata joined |
| `per_gene_selection.tsv` | dN/dS per gene, and whether each gene carries more non-synonymous change than its length predicts |
| `genome_selection.tsv` | Genome-wide dN/dS against the Nei-Gojobori site expectation |
| `regions_of_interest.tsv` | Whether named regions within a chosen gene carry an excess of non-synonymous change |
| `bottleneck.tsv` | Founding population size per host, with likelihood intervals |
| `consensus_allele_changes.tsv` | Alleles reaching majority frequency, and whether each was detectable in the source |
| `raup_crick_<batch>.tsv`, `pcoa_<batch>.tsv` | Whether hosts share a viral population or each follow their own trajectory |
| `results/figures/` | Frequency by gene, selection histogram, founding population sizes, variant trajectories |

Two selection tests are reported because they answer different questions. dN/dS asks about the **composition** of a gene's variation, given that roughly four in five possible single-base changes are non-synonymous by the genetic code alone. The density test asks how **much** variation a gene carries relative to its share of the coding genome. A gene can pass one and fail the other, and reporting only one of them is how a gene with eight non-synonymous and no synonymous variants gets mistaken for a selection signal when the genetic code alone predicts it.

---

## Usage

**Fetch the reference and build the annotation database**

```
mkdir -p resources
efetch -db nucleotide -id <ACCESSION> -format fasta > resources/virus_reference.fasta
bash workflow/scripts/build_snpeff_db.sh virus_reference <ACCESSION>
```

**Describe your samples**

Edit `config/samples.tsv`, one row per library:

| column | meaning |
|---|---|
| `sample` | unique library name; must match the name used in the VCF |
| `participant` | the host this library came from |
| `day` | days since infection or first sample; `0` for the source population |
| `batch` | sequencing run, so that runs are never compared directly |
| `fq1`, `fq2` | paths to the paired FASTQ files |

Then set the `genes` block, `source_sample` and the thresholds in `config/config.yaml`.

**Run viparse**

```
snakemake --snakefile workflow/Snakefile --dry-run --cores 1
snakemake --snakefile workflow/Snakefile --use-conda --cores 8
```

> [!NOTE]
> Every rule declares its own conda environment under `workflow/envs/`, so nothing needs installing by hand beyond Snakemake itself and NCBI EDirect. Pass `--cores` to suit your machine; alignment and calling are the only steps that benefit much from more than four.

---

## Testing

A small synthetic dataset ships with the repository, so the workflow can be run end to end without real sequence data and without a cluster.

```
python3 test/smoke_test.py

snakemake --snakefile workflow/Snakefile --configfile test/config.yaml --use-conda --cores 4
```

`test/` holds a 2,400 bp synthetic reference with two in-frame open reading frames, plus paired reads for a simulated source population and two simulated hosts sampled twice each, at roughly 700x. Six variants are planted at known frequencies, including one that rises from 1.8% in the source to 78% in one host.

> [!NOTE]
> Everything in `test/` is simulated. There is no real sequence data in this repository. Because the planted frequencies are recorded in `test/expected_variants.tsv`, the test is self-checking: compare `results/tables/variant_table.tsv` against it and the frequencies should agree to within about five percentage points, which is sampling noise at this depth.

---

## Design notes

**One joint pileup, not per-sample calling.** Every position is reported in every sample, which is what lets an allele absent from the source population be distinguished from one that was merely not called there. Without this, a variant sitting below the calling threshold in the source looks identical to one that arose de novo.

**Thresholds applied exactly once.** `variant_table.py` is the only place the frequency and depth filters are applied. Everything downstream reads its output, so no analysis can silently use a different filter from the one in your methods.

**The detection floor is reported, not assumed.** For consensus-allele changes the alternate-read count in the source is tested against the per-base error rate, and the smallest read count that would have cleared that test is written out alongside. Below that floor an allele cannot be distinguished from sequencing error, so viparse reports "not detectable" rather than "arose de novo".

**Raup-Crick on both scales.** The 0 to 1 and the -1 to +1 conventions are both in the output, because slopes fitted to one are exactly twice those fitted to the other.

**Principal coordinates, not NMDS.** The ordination reports variance explained and the share of negative eigenvalue mass, which Raup-Crick being non-metric makes substantial. It does not report a stress value, because principal coordinates analysis does not have one.

---

## Caveats

> [!IMPORTANT]
> Founding population estimation is a reimplementation of the beta-binomial method described by Sobel Leonard et al. (2017), not a port of any particular codebase. Validate it against your own estimates before relying on it. Note also the 2019 correction to that paper: the method stands, but its influenza bottleneck estimates were withdrawn by the authors and should not be used as a comparator.

- SnpEff is pinned to `5.4.0a`, the nearest build bioconda carries. Bioconda does not package every lettered point release, so if you need an exact version for reproducibility, download the jar from the SnpEff site rather than loosening the pin. Check what your channel has with `conda search -c bioconda snpeff`.
- Gene names in the config must match what SnpEff reports, either by name or as its internal `Gene_<start>_<end>` form, both of which are accepted.
- Gene spans and region boundaries are configuration, not fact, and should be changed deliberately and cited in your methods.
- Multiallelic sites are skipped rather than split. Split them upstream if your data have any; each one skipped is logged.
- Single-segment genomes. A segmented virus needs the gene block and the reference handling extending to multiple records.

---

## Associated publication

<!-- Complete once the manuscript is submitted. -->

viparse was generalised from the analysis pipeline written for a human RSV-A challenge study:

Kose, S. H. *et al.* Within host genomic diversity and selection during experimental human RSV-A infection. (in preparation)

---

## Citation

If you use this workflow or adapt components in your research, please cite:

**Kose, S. H. (2026).** *viparse: a Snakemake workflow for viral WGS variant calling and within-host diversity analysis.* GitHub repository: [https://github.com/kose-bioinfo/viparse](https://github.com/kose-bioinfo/viparse)

### Acknowledgements

<!-- Add collaborators and funding here. -->

---

## References

Nei, M., & Gojobori, T. (1986). Simple methods for estimating the numbers of synonymous and nonsynonymous nucleotide substitutions. *Molecular Biology and Evolution*, 3(5), 418-426.

Sobel Leonard, A., Weissman, D. B., Greenbaum, B., Ghedin, E., & Koelle, K. (2017). Transmission bottleneck size estimation from pathogen deep-sequencing data, with an application to human influenza A virus. *Journal of Virology*, 91(14), e00171-17.

Chase, J. M., Kraft, N. J. B., Smith, K. G., Vellend, M., & Inouye, B. D. (2011). Using null models to disentangle variation in community dissimilarity from variation in alpha-diversity. *Ecosphere*, 2(2), art24.

Wong, B. (2011). Points of view: Color blindness. *Nature Methods*, 8(6), 441.

---

## Licence

MIT. See [LICENSE](LICENSE).
