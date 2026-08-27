fastp -i ${sample}_1.fq.gz -I ${sample}_2.fq.gz -o clean.${sample}_R1.fq.gz -O clean.${sample}_R2.fq.gz --detect_adapter_for_pe -w 4 --compression 9 -h log/${sample}.html -j log/${sample}.json &&
hisat2 --dta -x ~/data/iwgsc_refseqv1.0_all_chromosomes/hisatidx/ChineseSpring.hisat2 -p 4 -1 clean.${sample}_R1.fq.gz -2 clean.${sample}_R2.fq.gz  | samtools view -@ 8 -bS - | samtools sort -@ 4 - -o bamfiles/${sample}.bam &&
rm clean.${sample}_R1.fq.gz clean.${sample}_R2.fq.gz &&

#count using featureCount
featureCounts -T 4 -t exon -p -P -B -C -g gene_id -a ~/data/iwgsc_refseqv1.1_genes_2017July06/IWGSC_v1.1_HC_20170706.gtf -o featurecount/${sample}.feacount.txt bamfiles/${sample}.bam
rm samfiles/${sample}.sam && 
rm clean.${sample}_R1.fq.gz clean.${sample}_R2.fq.gz 
