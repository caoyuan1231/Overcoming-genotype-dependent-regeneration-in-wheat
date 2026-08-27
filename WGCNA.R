library(WGCNA)
library(qs)
library(tidyverse)

enableWGCNAThreads()

tpm <- qread("tpm.vst.qs")
datExpr0 <- as.data.frame(t(tpm))

network_type <- "unsigned"
powers <- c(1:10, seq(from = 12, to = 30, by = 2))
sft <- pickSoftThreshold(
  datExpr0, powerVector = powers, networkType = network_type,
  verbose = 5, RsquaredCut = 0.8, blockSize = 5000
)
print(sft)

power <- sft$powerEstimate
print(power)

nGenes <- ncol(datExpr0)
corType <- "pearson"
maxPOutliers <- 0.1

net <- blockwiseModules(
  datExpr0, power = power, maxBlockSize = nGenes,
  TOMType = network_type, minModuleSize = 100,
  reassignThreshold = 0, mergeCutHeight = 0.25,
  numericLabels = TRUE, pamRespectsDendro = FALSE,
  saveTOMs = TRUE, corType = corType,
  maxPOutliers = maxPOutliers, loadTOMs = TRUE,
  saveTOMFileBase = "WGCNA.tom", verbose = 3
)

moduleLabels <- net$colors
moduleColors <- labels2colors(moduleLabels)
table(net$colors)

colordf <- as.data.frame(moduleLabels)
colordf$geneid <- rownames(colordf)
colordf$color <- labels2colors(moduleLabels)

MEs <- net$MEs
MEs_col <- MEs
colnames(MEs_col) <- paste0("ME", labels2colors(as.numeric(str_replace_all(colnames(MEs), "ME", ""))))
MEs_col <- orderMEs(MEs_col)

nSamples <- nrow(datExpr0)
robustY <- ifelse(corType == "pearson", TRUE, FALSE)

trait <- "pheno.txt"
if (trait != "") {
  traitData <- read.table(
    file = trait, sep = "\t", header = TRUE, row.names = 1,
    check.names = FALSE, comment = "", quote = ""
  )
  sample_names <- rownames(datExpr0)
  traitData <- traitData[match(sample_names, rownames(traitData)), ]
}

if (corType == "pearson") {
  modTraitCor <- cor(MEs_col, traitData, use = "p")
  modTraitP <- corPvalueStudent(modTraitCor, nSamples)
} else {
  modTraitCorP <- bicorAndPvalue(MEs_col, traitData, robustY = robustY)
  modTraitCor <- modTraitCorP$bicor
  modTraitP <- modTraitCorP$p
}

textMatrix <- paste(signif(modTraitCor, 2), "\n(", signif(modTraitP, 1), ")", sep = "")
dim(textMatrix) <- dim(modTraitCor)

pdf("WGCNA.pdf", width = 8, height = 12)
labeledHeatmap(
  Matrix = modTraitCor, xLabels = colnames(traitData),
  yLabels = colnames(MEs_col), cex.lab = 0.5,
  ySymbols = colnames(MEs_col), colorLabels = FALSE,
  colors = blueWhiteRed(50), textMatrix = textMatrix,
  setStdMargins = FALSE, cex.text = 0.5, zlim = c(-1, 1),
  main = "Module-trait relationships"
)
dev.off()

qsave(mget(ls()), "WGCNA.qs", nthreads = 32)
