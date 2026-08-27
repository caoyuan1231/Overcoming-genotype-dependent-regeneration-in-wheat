#!/usr/bin/env bash
set -euo pipefail

# Run this R block in R to apply inverse normal transformation to expression values.
: <<'RSCRIPT'
timepoints <- c("timepoint")

inverse_normal_transform <- function(x) {
  qnorm((rank(x, na.last = "keep") - 0.5) / sum(!is.na(x)))
}

for (timepoint in timepoints) {
  input_file <- paste0("../expression_bcf_", timepoint, ".bed")
  output_file <- paste0("expression_method1_INT_", timepoint, ".bed")

  raw_data <- read.table(
    input_file, header = TRUE, sep = "\t",
    check.names = FALSE, comment.char = "",
    stringsAsFactors = FALSE
  )

  meta_info <- raw_data[, 1:4]
  expr_mat <- raw_data[, 5:ncol(raw_data)]
  expr_filtered <- expr_mat
  meta_filtered <- meta_info

  expr_int <- t(apply(expr_filtered, 1, inverse_normal_transform))
  colnames(expr_int) <- colnames(expr_filtered)

  method1_res <- cbind(meta_filtered, expr_int)
  write.table(method1_res, output_file, sep = "\t", quote = FALSE, row.names = FALSE)
  print(paste0("Finished INT normalization for ", timepoint, ": ", output_file))
}
RSCRIPT

timepoint="timepoint"
tensorqtl_prefix="tpm_${timepoint}_m1"

# Run cis nominal eQTL mapping within the selected genomic window.
python3 -m tensorqtl \
  ./geno \
  "expression_${timepoint}.bed" \
  "${tensorqtl_prefix}" \
  --covariates /path/to/gwas/pca/pca_top3_transposed.txt \
  --mode cis_nominal \
  --window 2500000

# Run trans eQTL mapping with batched genotype-phenotype testing.
python3 -m tensorqtl \
  ./geno \
  "expression_${timepoint}.bed" \
  "${tensorqtl_prefix}" \
  --covariates /path/to/gwas/pca/pca_top3_transposed.txt \
  --mode trans \
  --batch_size 500 \
  --window 2500000
