library(tidyverse)
library(DESeq2)
library(qs)

timepoint <- "timepoint"

group <- read_tsv("./group.txt")
group$class <- gsub("noclass", "other", group$class)

group.induce <- group %>%
  filter(class == "CI recalcitrant") %>%
  pull(name)
group.diff <- group %>%
  filter(class == "CD recalcitrant") %>%
  pull(name)
group.shoot <- group %>%
  filter(class == "SR recalcitrant") %>%
  pull(name)
group.high <- group %>%
  filter(class == "highly regenerable") %>%
  pull(name)

all.count <- read_tsv("All_count.txt")
all.count <- as.data.frame(all.count)
rownames(all.count) <- all.count$GeneID

count.timepoint <- all.count %>%
  dplyr::select(contains(timepoint))

# Compare two regeneration classes at the selected timepoint.
group1.high.count.timepoint <- count.timepoint %>%
  dplyr::select(contains(c(group.high)))
group1.low.count.timepoint <- count.timepoint %>%
  dplyr::select(contains(c(group.induce)))

group1.high.low.count.timepoint <- cbind(group1.high.count.timepoint, group1.low.count.timepoint)
group <- data.frame(
  V1 = c(rep("high", ncol(group1.high.count.timepoint)), rep("low", ncol(group1.low.count.timepoint)))
)
group$V1 <- factor(group$V1, levels = unique(group$V1))

dds <- DESeqDataSetFromMatrix(
  countData = group1.high.low.count.timepoint,
  colData = group,
  design = ~ V1
)
deg <- DESeq(dds)
res <- results(deg)
result <- as.data.frame(res)

result.group1.timepoint <- result
result <- result %>%
  filter(padj < 0.05)

result.normal.abnormal.timepoint.group1 <- result %>%
  filter(padj < 0.05 & abs(log2FoldChange) > 0.58)
updeg.result.normal.abnormal.timepoint.group1 <- result.normal.abnormal.timepoint.group1 %>%
  filter(log2FoldChange > 0.58)
downdeg.result.normal.abnormal.timepoint.group1 <- result.normal.abnormal.timepoint.group1 %>%
  filter(log2FoldChange < -0.58)
