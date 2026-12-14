#!/usr/bin/env Rscript
# Maximum-RMP autosomal STR profile from allele-frequency data
#
# For each locus, select the unordered diploid genotype with the highest
# Hardy-Weinberg genotype frequency (p^2 for homozygotes; 2pq for
# heterozygotes). The product across independent loci is the maximum
# multilocus random match probability (RMP) for the supplied frequencies.
#
# Assumptions: Hardy-Weinberg equilibrium, theta = 0, independent loci.
# The procedure does NOT require genotypes to be heterozygous.
#
# Usage: Rscript max_rmp_str_profile.R path/to/frequencies.csv [output_directory]
# With no arguments, R prompts you to choose a CSV interactively.
# Input: an 'Allele' column and one numeric allele-frequency column per locus.
# Missing/non-positive frequencies are excluded for each locus.
#
# This is a documented adaptation of the script used in the associated study;
# the genotype enumeration, selection criterion and RMP calculations are
# unchanged. No external R packages are required.

args <- commandArgs(trailingOnly = TRUE)
input_path <- if (length(args) >= 1L) args[[1L]] else file.choose()
output_dir <- if (length(args) >= 2L) args[[2L]] else "."
if (!file.exists(input_path)) stop("Input file does not exist: ", input_path)
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

freqs <- read.csv(input_path, check.names = FALSE, stringsAsFactors = FALSE)
if (!"Allele" %in% names(freqs)) {
  stop("Input CSV must have a column named 'Allele'.")
}
alleles <- as.character(freqs$Allele)
loci <- setdiff(names(freqs), "Allele")
if (!length(loci)) stop("No locus frequency columns were found.")
if (anyNA(alleles) || any(!nzchar(alleles))) {
  stop("All allele identifiers in the 'Allele' column must be present.")
}
cat("Loci found:", length(loci), "\n")

most_frequent_genotype <- function(locus) {
  p <- suppressWarnings(as.numeric(freqs[[locus]]))
  # Exclude absent, missing, or zero allele frequencies.
  valid <- !is.na(p) & is.finite(p) & p > 0
  p <- p[valid]
  a <- alleles[valid]
  if (!length(p)) stop("No positive allele frequencies for locus: ", locus)
  if (any(p > 1)) stop("Allele frequency greater than 1 at locus: ", locus)
  if (anyDuplicated(a)) stop("Duplicate allele identifiers at locus: ", locus)
  # Read the frequency table as supplied; do not normalize it silently.
  total <- sum(p)
  if (abs(total - 1) > 0.02) {
    warning(sprintf("Frequencies for %s sum to %.5f (expected approximately 1).", locus, total))
  }

  pairs <- expand.grid(i = seq_along(p), j = seq_along(p))
  pairs <- pairs[pairs$i <= pairs$j, , drop = FALSE]
  genotype_frequency <- ifelse(
    pairs$i == pairs$j,
    p[pairs$i]^2,
    2 * p[pairs$i] * p[pairs$j]
  )
  best <- which.max(genotype_frequency)  # first in case of exact ties
  data.frame(
    Locus = locus,
    Allele1 = a[pairs$i[best]],
    Allele2 = a[pairs$j[best]],
    Genotype_frequency = genotype_frequency[best],
    stringsAsFactors = FALSE
  )
}

profile <- do.call(rbind, lapply(loci, most_frequent_genotype))
rownames(profile) <- NULL

RMP <- prod(profile$Genotype_frequency)
log10_RMP <- sum(log10(profile$Genotype_frequency))
reciprocal_RMP <- 1 / RMP
log10_reciprocal_RMP <- -log10_RMP

print(profile, row.names = FALSE)
cat("\nMaximum multilocus RMP: ", format(RMP, scientific = TRUE), "\n", sep = "")
cat("log10(RMP): ", format(log10_RMP, digits = 12), "\n", sep = "")
cat("1/RMP: ", format(reciprocal_RMP, scientific = TRUE), "\n", sep = "")
cat("log10(1/RMP): ", format(log10_reciprocal_RMP, digits = 12), "\n", sep = "")

write.csv(profile, file.path(output_dir, "max_rmp_profile.csv"), row.names = FALSE)
summary_table <- rbind(
  profile,
  data.frame(
    Locus = c("RMP TOTAL", "1/RMP"),
    Allele1 = c("", ""), Allele2 = c("", ""),
    Genotype_frequency = c(RMP, reciprocal_RMP),
    stringsAsFactors = FALSE
  )
)
write.csv(summary_table, file.path(output_dir, "max_rmp_profile_with_summary.csv"),
          row.names = FALSE, na = "")
cat("Outputs saved in: ", normalizePath(output_dir), "\n", sep = "")
