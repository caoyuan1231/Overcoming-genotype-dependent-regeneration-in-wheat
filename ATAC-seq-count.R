library(DiffBind)
library(tidyverse)

sampleinfo <- read.csv("sampleinfo.csv")
sample <- dba(sampleSheet = sampleinfo)
peak <- read.table("ref.bed", header = FALSE, stringsAsFactors = FALSE)

dba_count_CPM <- dba.count(
  sample, peaks = peak, score = DBA_SCORE_TMM_READS_EFFECTIVE_CPM,
  bUseSummarizeOverlaps = TRUE, filter = 0, summits = FALSE,
  bParallel = TRUE
)
diffbindres <- as.data.frame(dba_count_CPM$peaks)

write_tsv(diffbindres, "DiffBind.res.txt")
save.image(file = "diffbind.res.RData")

diffbindres <- diffbindres %>%
  mutate(peakname = paste0(Chr, ":", Start, "-", End))

diffbindres.cpm <- diffbindres %>%
  dplyr::select(peakname, contains("Score"))
colnames(diffbindres.cpm) <- c("peakname", paste0(sampleinfo$SampleID, sampleinfo$Replicate))
write_tsv(diffbindres.cpm, "diffbindres.cpm.txt")

diffbindres.reads <- diffbindres %>%
  dplyr::select(peakname, contains("Reads") & !contains("cReads"))
colnames(diffbindres.reads) <- c("peakname", paste0(sampleinfo$SampleID, sampleinfo$Replicate))
write_tsv(diffbindres.reads, "diffbindres.counts.txt")
