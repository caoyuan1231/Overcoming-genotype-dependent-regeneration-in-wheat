#!/usr/bin/env bash
#BSUB -J ${sample}
#BSUB -n 4
#BSUB -q standardA
#BSUB -o ${sample}.out
#BSUB -e ${sample}.err
#BSUB -M 409600

set -euo pipefail

sample="${sample:-sample}"

# Create output directories for alignments, signal tracks, logs, peaks, and temporary SAM files.
mkdir -p bamfiles bw log peak samfiles

# Trim adapters and low-quality bases from paired-end ATAC-seq reads.
fastp \
  -i "${sample}_R1.fq.gz" \
  -I "${sample}_R2.fq.gz" \
  -o "clean.${sample}_R1.fq.gz" \
  -O "clean.${sample}_R2.fq.gz" \
  --detect_adapter_for_pe \
  -w 8 \
  --compression 9 \
  -h "log/${sample}.html" \
  -j "log/${sample}.json"

# Align cleaned reads to the reference genome and keep high-quality properly paired fragments.
bwa mem \
  -M \
  -t 8 \
  /path/to/bwa/index/reference.bwa.index \
  "clean.${sample}_R1.fq.gz" \
  "clean.${sample}_R2.fq.gz" |
  samtools view -@ 8 -bS -F 1804 -f 2 -q 30 - |
  samtools sort -@ 8 -o "bamfiles/${sample}.filtered.bam" -

# Remove cleaned FASTQ files after the filtered BAM has been generated.
rm "clean.${sample}_R1.fq.gz" "clean.${sample}_R2.fq.gz"

# Mark and remove PCR duplicates to reduce technical bias in peak calling.
java -XX:ParallelGCThreads=8 -Xmx40g -jar /path/to/picard.jar MarkDuplicates \
  -I "bamfiles/${sample}.filtered.bam" \
  -O "bamfiles/${sample}.rmdup.bam" \
  -M "log/${sample}.rmdup.metrics.txt" \
  -REMOVE_DUPLICATES true

# Index the deduplicated BAM file for downstream tools.
samtools index -c "bamfiles/${sample}.rmdup.bam"

# Convert the deduplicated BAM file to a normalized bigWig track for genome-browser visualization.
bamCoverage \
  -p 8 \
  -bs 10 \
  --effectiveGenomeSize 14600000000 \
  --normalizeUsing RPKM \
  --smoothLength 50 \
  -b "bamfiles/${sample}.rmdup.bam" \
  -o "bw/${sample}.bw"

# Call open chromatin peaks from paired-end ATAC-seq fragments.
macs2 callpeak \
  -t "bamfiles/${sample}.rmdup.bam" \
  -q 0.05 \
  -f BAMPE \
  --nomodel \
  --extsize 200 \
  --shift -100 \
  -g 14600000000 \
  -n "${sample}"
