## Somatic-series miRNA DE with S2 replicate 3 (library S2-DKM-3) left out: the model of scripts/DE_stages_voomQWB.R
## (DESeq2 size factors with the Unaligned row, voomWithQualityWeights with var.group = stage, treat |log2FC| 0.5, BH < 0.01),
## refitted on the somatic libraries of stages S1-S6 with and without that library.
## Control: the fit with all libraries must reproduce the deposited calls (results/miRNA_DE) in every somatic comparison.
## Output: results/sensitivity_S2_rep3.tsv
suppressPackageStartupMessages({library(DESeq2); library(limma); library(edgeR)})
DROP <- "S2-DKM-3"
dd <- readRDS("data/miRNA_counts_DESeqDataSet.rds")
cc <- paste0("SE", 2:6, "_vs_SE", 1:5)
lv <- function(x) sub("^([A-Z]+)(.*)$", "\\1_\\2", x); mk <- function(x) make.names(x)
fit <- function(d) {
  d <- estimateSizeFactors(d); cnt <- counts(d); ls <- sizeFactors(d) * exp(mean(log(colSums(cnt))))
  cnt <- cnt[rownames(cnt) != "Unaligned", ]
  grp <- droplevels(factor(d$StageType)); y <- DGEList(cnt, group = grp, lib.size = ls)
  keep <- filterByExpr(y, group = grp); y <- y[keep, , keep.lib.sizes = TRUE]
  levels(grp) <- mk(levels(grp)); design <- model.matrix(~ 0 + grp); colnames(design) <- levels(grp)
  cm <- makeContrasts(contrasts = sapply(cc, function(z) { p <- strsplit(z, "_vs_")[[1]]; paste0(mk(lv(p[1])), "-", mk(lv(p[2]))) }), levels = design); colnames(cm) <- cc
  v <- voomWithQualityWeights(y, design, var.group = grp)
  f <- treat(contrasts.fit(lmFit(v, design), cm), fc = 2^0.5)
  lapply(setNames(cc, cc), function(z) { t <- topTreat(f, coef = z, number = Inf, sort.by = "none")
    k <- t$adj.P.Val < 0.01 & rownames(t) != "Unaligned"; list(up = rownames(t)[k & t$logFC > 0], dn = rownames(t)[k & t$logFC < 0]) }) }
d0 <- dd[, dd$Dataset == "SE" & !dd$StageType %in% c("SE_7", "SE_8")]
stopifnot(sum(colnames(d0) == DROP) == 1)
cat("somatic libraries S1-S6:", ncol(d0), "| S2 libraries:", paste(colnames(d0)[d0$StageType == "SE_2"], collapse = " "), "\n")
base <- fit(d0); drop <- fit(d0[, colnames(d0) != DROP])
ok <- sapply(cc, function(z) { o <- read.csv(file.path("results/miRNA_DE", paste0(z, "_miRresults.csv")))
  k <- !is.na(o$padj) & o$padj < 0.01 & o$miR != "Unaligned"
  setequal(o$miR[k & o$log2FoldChange > 0], base[[z]]$up) && setequal(o$miR[k & o$log2FoldChange < 0], base[[z]]$dn) })
cat("control: fit with all libraries reproduces the deposited calls in", sum(ok), "of", length(cc), "comparisons\n")
if (!all(ok)) stop("CONTROL FAILED")
tab <- do.call(rbind, lapply(cc, function(z) data.frame(comparison = z, up_all = length(base[[z]]$up), down_all = length(base[[z]]$dn),
  up_without_S2_3 = length(drop[[z]]$up), down_without_S2_3 = length(drop[[z]]$dn))))
write.table(tab, "results/sensitivity_S2_rep3.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(tab, row.names = FALSE)
