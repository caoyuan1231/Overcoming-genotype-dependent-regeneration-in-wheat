#!/usr/bin/env bash
set -euo pipefail

timepoint="timepoint"
phenotype="phenotype"

# Test colocalized effects between GWAS signals and cis-eQTL signals.
smr \
  --bfile /path/to/genotype/MP \
  --gwas-summary "./${phenotype}.smr.txt" \
  --beqtl-summary "/path/to/tensorqtl/normalization_data/tpm_${timepoint}/smr_${timepoint}.cis" \
  --peqtl-smr 1e-4 \
  --heidi-min-m 2 \
  --out "./smr_tpm_${timepoint}_${phenotype}.cis10000kb" \
  --thread-num 4 \
  --cis-wind 10000

# Test colocalized effects between GWAS signals and trans-eQTL signals.
smr \
  --bfile /path/to/genotype/MP \
  --gwas-summary "./${phenotype}.smr.txt" \
  --beqtl-summary "/path/to/tensorqtl/normalization_data/tpm_${timepoint}/smr_${timepoint}.trans" \
  --peqtl-smr 5e-6 \
  --peqtl-trans 5e-6 \
  --heidi-min-m 2 \
  --out "./smr_tpm_${timepoint}_${phenotype}.trans10000kb" \
  --thread-num 4 \
  --trans \
  --trans-wind 5000
