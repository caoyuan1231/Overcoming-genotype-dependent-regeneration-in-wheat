#!/usr/bin/env bash
set -euo pipefail

sample="sample"
region="chromosome_region"
reference="/path/to/reference/genome.fa"

# Align paired-end whole-genome reads to the reference genome and write a coordinate-sorted BAM file.
bwa mem \
  -M \
  -Y \
  -t 8 \
  -R "@RG\tID:${sample}\tLB:${sample}\tPL:ILLUMINA\tSM:${sample}" \
  /path/to/bwa/index/IWGSC.2part \
  "../clean_${sample}_f1.fastq.gz" \
  "../clean_${sample}_r2.fastq.gz" |
  samtools view -@ 8 -bS - |
  samtools sort -@ 8 - -o "./${sample}.bam"

# Index the sorted BAM file for duplicate marking and variant calling.
samtools index -@ 8 "${sample}.bam"

# Create a directory for duplicate-marking metrics.
mkdir -p picardlog

# Mark and remove duplicate reads before GVCF generation.
java -XX:ParallelGCThreads=8 -Xmx40g -jar /path/to/picard.jar MarkDuplicates \
  -I "./${sample}.bam" \
  -O "./${sample}.rmdup.bam" \
  -M "picardlog/${sample}.rmdup.metrics.txt" \
  -REMOVE_DUPLICATES true

# Index the deduplicated BAM file for GATK.
samtools index -@ 8 "${sample}.rmdup.bam"

# Generate a sample-level GVCF for the selected genomic region.
gatk --java-options "-Xmx40G" HaplotypeCaller \
  -R "${reference}" \
  --intervals "${region}" \
  -I "${sample}.rmdup.bam" \
  -O "${region}.${sample}.g.vcf.gz" \
  --tmp-dir "${sample}_${region}" \
  --native-pair-hmm-threads 4 \
  -ERC GVCF

# Merge sample-level GVCFs into one regional GVCF before joint genotyping.
gatk --java-options "-Xmx40G" CombineGVCFs \
  -R "${reference}" \
  -L "${region}" \
  --variant "/path/to/gvcf/${sample}.g.vcf.gz" \
  -O "${region}.g.vcf.gz"

# Index the merged regional GVCF.
bcftools index "${region}.g.vcf.gz"

# Jointly genotype the merged GVCF to produce a multi-sample VCF.
gatk --java-options "-Xmx40g" GenotypeGVCFs \
  -R "${reference}" \
  -V "${region}.g.vcf.gz" \
  -O "${region}.vcf.gz"

# Remove intermediate regional GVCF files after joint genotyping.
rm "${region}.g.vcf.gz"*

# Retain SNP variants from the jointly genotyped VCF.
gatk --java-options "-Xmx40G" SelectVariants \
  -R "${reference}" \
  -V "${region}.vcf.gz" \
  --select-type-to-include SNP \
  -O "${region}.snp.vcf.gz"

# Index the SNP-only VCF before filtering.
bcftools index "${region}.snp.vcf.gz"

# Apply hard filters to remove low-confidence SNP calls.
gatk --java-options "-Xmx40G" VariantFiltration \
  -R "${reference}" \
  -V "${region}.snp.vcf.gz" \
  -O "${region}.filter.snp.vcf.gz" \
  --filter-name "filter" \
  --filter-expression "QD < 2.0 || FS > 60.0 || MQ < 40.0 || MQRankSum < -12.5 || ReadPosRankSum < -8.0"
