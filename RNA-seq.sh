#!/usr/bin/env bash
set -euo pipefail

sample="${sample:-sample}"

# Create output directories for alignments, read counts, and quality-control logs.
mkdir -p bamfiles featurecount log

# Trim adapters and low-quality bases from paired-end RNA-seq reads.
fastp \
  -i "${sample}_1.fq.gz" \
  -I "${sample}_2.fq.gz" \
  -o "clean.${sample}_R1.fq.gz" \
  -O "clean.${sample}_R2.fq.gz" \
  --detect_adapter_for_pe \
  -w 4 \
  --compression 9 \
  -h "log/${sample}.html" \
  -j "log/${sample}.json"

# Align cleaned RNA-seq reads to the reference transcriptome-aware genome index.
hisat2 \
  --dta \
  -x /path/to/hisat2/index/reference.hisat2 \
  -p 4 \
  -1 "clean.${sample}_R1.fq.gz" \
  -2 "clean.${sample}_R2.fq.gz" |
  samtools view -@ 8 -bS - |
  samtools sort -@ 4 - -o "bamfiles/${sample}.bam"

# Remove cleaned FASTQ files after the BAM file has been generated.
rm "clean.${sample}_R1.fq.gz" "clean.${sample}_R2.fq.gz"

# Count exon-overlapping paired-end reads for each gene.
featureCounts \
  -T 4 \
  -t exon \
  -p \
  -P \
  -B \
  -C \
  -g gene_id \
  -a /path/to/annotation/IWGSC_v1.1_HC_20170706.gtf \
  -o "featurecount/${sample}.featurecount.txt" \
  "bamfiles/${sample}.bam"
