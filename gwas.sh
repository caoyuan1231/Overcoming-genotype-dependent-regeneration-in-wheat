#!/usr/bin/env bash
set -euo pipefail

phenotype="phenotype"

# Convert the filtered VCF into PLINK binary files for GEMMA.
plink --vcf ./final.vcf.gz --out final --allow-extra-chr --make-bed

# Match phenotype records to PLINK sample order and append phenotype columns to the FAM file.
awk '{print $1}' final.fam |
  while read -r sample; do
    grep "${sample}" ./pheno_all.txt
  done |
  awk -v OFS="\t" '{print $2,$3,$4,$5,$6,$7,$8,$9,$10,$11,$12,$13,$14}' > p.txt

awk -v OFS="\t" '{print $1,$2,$3,$4,$5}' final.fam |
  paste - p.txt > temp
mv temp final.fam

# Estimate the relatedness matrix used to control population structure.
gemma -bfile ./final -gk 1 -o final.kinship

# Run the linear mixed model association test for the selected phenotype.
gemma -bfile ./final -k ./final.kinship.cXX.txt -lmm 1 -o "${phenotype}.lmm" -n 1
