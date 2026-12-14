# Maximum-RMP STR profile

R script for constructing a **theoretical single-source autosomal STR genotype with the maximum multilocus random match probability (RMP)** from a user-supplied allele-frequency table. Prepared for reproducibility alongside a study of analytical stability in EuroForMix.

## What it does

For each locus, the script examines all unordered diploid genotypes and selects the most frequent under Hardy–Weinberg equilibrium:

- Homozygote `A/A`: `p(A)^2`
- Heterozygote `A/B`: `2 * p(A) * p(B)`

The multilocus RMP is the product of the selected genotype frequencies across loci. The script also computes `log10(RMP)`, `1/RMP`, and `log10(1/RMP)`. **Maximum-RMP does not mean every locus must be heterozygous.**

### Assumptions and scope

- Hardy–Weinberg equilibrium (`theta = 0`).
- Independent, unlinked STR loci.
- Frequencies are supplied by the user and interpreted as-is (not silently normalized).
- The selected profile maximizes the product of genotype frequencies **for the supplied loci and frequency table**.
- `1/RMP` is a theoretical reciprocal match probability; it is not automatically equal to an LR computed by continuous probabilistic genotyping on incomplete or degraded evidence.
- The code does not perform DNA profile simulation, EuroForMix inference, or empirical validation.

## Requirements

Base R only; no additional packages needed.

## Input file

A CSV with a column named **`Allele`** and one frequency column for each locus, e.g.:

```csv
Allele,Locus_A,Locus_B
10,0.40,0.20
11,0.35,0.50
12,0.25,0.30
```

Each locus column should contain allele frequencies summing approximately to 1. Empty cells or zero frequencies may be used for alleles absent at a particular locus. Keep allele labels as strings to preserve microvariant notation. The script warns if frequencies differ from 1 by more than 0.02; check input quality before use. Duplicate allele labels within a locus are not permitted.

The Argentine STRidER frequency database and the PowerPlex Fusion 6C loci were used for the associated study. **The frequency file is not included here**; obtain and document the exact database accession/version and permission to redistribute data before adding it to a public repository.

## Run

From a terminal:

```bash
Rscript max_rmp_str_profile.R path/to/allele_frequencies.csv output
```

Or open the script in R/RStudio and run it without arguments to select a CSV interactively. Default output directory is the current working directory.

## Output

- `max_rmp_profile.csv`: selected alleles and genotype frequency for every locus.
- `max_rmp_profile_with_summary.csv`: same table plus total RMP and reciprocal RMP.
- Console output: RMP and log10 transformed values.

## Reproducibility notes

This cleaned script retains the original enumeration and `which.max` selection rule, and the Hardy–Weinberg/RMP calculations. The main changes are portability, English documentation, input checks, and an additional `log10(1/RMP)` console output. The script is deterministic: no random seeds are needed. Validate the output against the original study once the exact frequency CSV is supplied.

Before publishing, record the original source of the allele-frequency table (authors, STRidER accession, version, download date) and the R version used. Add your paper citation and repository license when finalized.
