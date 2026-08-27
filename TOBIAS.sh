#!/usr/bin/env bash
set -euo pipefail

sample="sample"
genome="/path/to/reference/genome.fasta"
motifs="/path/to/motifs.meme"
peaks="reference_peak.bed"

# Correct Tn5 insertion bias in ATAC-seq signal over the reference peak set.
TOBIAS ATACorrect \
  --bam "${sample}.bam" \
  --genome "${genome}" \
  --peaks "${peaks}" \
  --outdir "${sample}" \
  --prefix "${sample}" \
  --cores 4

# Enter the sample-specific TOBIAS output directory for downstream footprint analysis.
cd "${sample}"

# Calculate footprint scores from the corrected ATAC-seq signal.
TOBIAS FootprintScores \
  --signal "${sample}_corrected.bw" \
  --regions "../${peaks}" \
  --output "scored_${sample}_corrected.bw" \
  --cores 4

# Detect transcription-factor binding differences from motif and footprint signals.
TOBIAS BINDetect \
  --motifs "${motifs}" \
  --signals "scored_${sample}_corrected.bw" \
  --genome "${genome}" \
  --peaks "../${peaks}" \
  --outdir "BINDetect_${sample}_output" \
  --cond_names "${sample}" \
  --cores 4 \
  --skip-excel

# Merge bound motif regions across BINDetect results for peak annotation.
cat "BINDetect_${sample}_output"/*/beds/*_bound.bed > "${sample}.bed"

# Run this R block in R after TOBIAS finishes to annotate bound regions to nearby genes.
: <<'RSCRIPT'
library(ChIPseeker)
library(tidyverse)
library(Triticum.aestivum.IWGSC.TxDb)

sample <- "sample"
seqlevels(Triticum.aestivum.IWGSC.TxDb) <- gsub("chr", "", seqlevels(Triticum.aestivum.IWGSC.TxDb))

x <- annotatePeak(
  paste0("./", sample, ".bed"),
  TxDb = Triticum.aestivum.IWGSC.TxDb,
  tssRegion = c(-3000, 500),
  level = "gene",
  overlap = "all",
  genomicAnnotationPriority = c("Promoter", "Exon", "Intron", "5UTR", "3UTR", "Downstream", "Intergenic")
)

annopeak <- as.data.frame(x)
annopeak$annotation[
  annopeak$annotation == "Promoter (<=1kb)" |
    annopeak$annotation == "Promoter (1-2kb)" |
    annopeak$annotation == "Promoter (2-3kb)"
] <- "Promoter"
annopeak$annotation[annopeak$annotation == "Distal Intergenic"] <- "distal"
annopeak$annotation[annopeak$annotation == "Downstream (<=300bp)"] <- "downstream"

annopeak.1 <- annopeak[!grepl("\\(", annopeak$annotation), ]
annopeak.2 <- annopeak[grepl("\\(", annopeak$annotation), ]
annopeak.2$geneId <- str_extract(annopeak.2$annotation, "TraesCS\\w+")

annopeak <- rbind(annopeak.1, annopeak.2)
annopeak[annopeak$annotation != "distal" & annopeak$annotation != "Promoter" & annopeak$annotation != "downstream", ]$annotation <- "genic"

annopeak.proximal <- annopeak %>%
  filter(annotation %in% c("Promoter", "genic")) %>%
  arrange(distanceToTSS) %>%
  mutate(peakid = paste0(V7, ":", V8, "-", V9)) %>%
  distinct()

saveRDS(annopeak, paste0(sample, ".rds"))
write_tsv(annopeak.proximal, paste0(sample, ".txt"))
RSCRIPT

# Return to the parent working directory.
cd ..
