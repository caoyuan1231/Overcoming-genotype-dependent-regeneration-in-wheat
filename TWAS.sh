#!/usr/bin/env bash
set -euo pipefail

timepoint="timepoint"
phenotype="phenotype"
chromosome="chromosome"

# Train transcriptome prediction models for one chromosome and timepoint.
python /path/to/OTTERS/training.py \
  --OTTERS_dir=/path/to/OTTERS \
  --SDPR_dir=/path/to/SDPR \
  --anno_dir="/path/to/twas/geneinfo_summary_tpm_${timepoint}.txt" \
  --geno_dir=/path/to/twas/genotype/geno_clean \
  --sst_file="/path/to/twas/split_results/eQTL/tpm_${timepoint}/${chromosome}.txt" \
  --out_dir="Results_${phenotype}_tpm_${timepoint}_${chromosome}" \
  --chrom="${chromosome}" \
  --r2=0.2 \
  --models=PT,lassosum,SDPR,PRScs \
  --thread=1

# Test trained transcriptome models against GWAS summary statistics.
python /path/to/OTTERS/testing.py \
  --OTTERS_dir=/path/to/OTTERS \
  --weight_dir="Results_${phenotype}_tpm_${timepoint}_${chromosome}" \
  --models=P0.001,P0.05,lassosum,PRScs,SDPR \
  --anno_dir="/path/to/twas/geneinfo_summary_tpm_${timepoint}.txt" \
  --geno_dir=/path/to/twas/genotype/geno_clean \
  --out_dir="TWAS_${phenotype}_tpm_${timepoint}_${chromosome}" \
  --gwas_file="/path/to/twas/split_results/GWAS/${phenotype}/${chromosome}.txt" \
  --chrom="${chromosome}" \
  --thread=1
