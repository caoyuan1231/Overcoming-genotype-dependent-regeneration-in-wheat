#!/usr/bin/env bash
set -euo pipefail

timepoint="timepoint"
region_file="/path/to/region/list.txt"
reference_vcf="final.vcf.gz"

# Impute missing genotypes and phase haplotypes before downstream haplotype analysis.
java -Xmx30g -jar /path/to/beagle.jar \
  gt="${reference_vcf}" \
  out=beagled.final \
  impute=true \
  nthreads=32

# Annotate heterozygous genotype counts and remove variants with high heterozygosity.
bcftools index -c --threads 4 beagled.final.vcf.gz
bcftools +fill-tags --threads 4 beagled.final.vcf.gz -Oz -o het.beagled.final.vcf.gz -- -t AC_Het
bcftools index -c --threads 4 het.beagled.final.vcf.gz
bcftools view --threads 4 -e 'AC_Het > 10' het.beagled.final.vcf.gz -Oz -o filtered.het.beagled.final.vcf.gz
bcftools index -c --threads 4 filtered.het.beagled.final.vcf.gz

# Extract per-region VCF files using a region table with chromosome, start, end, and output prefix columns.
while read -r chromosome start end output_prefix; do
  bcftools filter \
    /path/to/prepare_for_matrixqtl/filtered.het.beagled.final.vcf.gz \
    --regions "${chromosome}:${start}-${end}" > "${output_prefix}.vcf"
done < "${region_file}"

# Run this R block in R after generating the per-region VCF files.
: <<'RSCRIPT'
library(geneHapR)
library(tidyverse)
library(data.table)

timepoint <- "timepoint"
tpm <- fread(paste0("../tpm.", timepoint, ".t.txt"))
tpm <- as.data.frame(tpm)
rownames(tpm) <- tpm$wgs
tpm <- tpm %>%
  dplyr::select(-1)

for (file in list.files(pattern = "*.vcf")) {
  tryCatch({
    geneid <- str_remove(file, "\\.vcf$")
    print(geneid)

    vcf <- import_vcf(file)
    hapResult <- vcf2hap(vcf)
    hapSummary <- as.data.frame(hap_summary(hapResult))
    res <- hapVsPheno(hap = hapResult, pheno = tpm, phenoName = geneid, minAcc = 4)

    output1 <- paste0(geneid, ".p.tpm_", timepoint, ".txt")
    output2 <- paste0(geneid, ".hap.tpm_", timepoint, ".txt")

    if (sum(as.character(res$T.Result) < 0.05) > 0) {
      write.table(res$T.Result, file = output1, row.names = TRUE, col.names = TRUE, sep = "\t", quote = FALSE)
      write.table(hapSummary, file = output2, row.names = TRUE, col.names = TRUE, sep = "\t", quote = FALSE)
    }
  }, error = function(e) {
    print(paste("Error occurred for file:", file))
  })
}
RSCRIPT

# Annotate variant effects on genes and protein-coding sequences.
java -Xmx64g -jar /path/to/snpeff/snpEff.jar \
  -stats wheat.html \
  -v wheat_v1 \
  final.vcf.gz > snpeff.vcf

# Extract key annotation fields from the SnpEff-annotated VCF.
java -Xmx64g -jar /path/to/snpeff/SnpSift.jar extractFields \
  snpeff.vcf CHROM POS REF ALT "ANN[0].GENE" "ANN[0].EFFECT" "ANN[0].IMPACT" > snpeff.tsv
