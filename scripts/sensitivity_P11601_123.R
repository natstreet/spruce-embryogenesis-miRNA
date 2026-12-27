## Sensitivity check: ZE miRNA DE with library P11601_123 (labelled PabB5C3_ZE_MIR1, probably B6C3, stage 6;
## not quantified in the article) added as a third ZE_6 replicate. Same model as scripts/DE_stages_voomQWB.R
## (voomWithQualityWeights, var.group = stage, treat |log2FC| 0.5, BH < 0.01).
## Inputs: data/miRNA_counts_DESeqDataSet.rds, data/miRNA_counts_P11601_123.tsv, results/miRNA_DE.
## Outputs: results/sensitivity_P11601_123/ (DE counts per comparison, stage weights, union changes).
suppressPackageStartupMessages({library(DESeq2); library(limma); library(edgeR)})
dd <- readRDS("data/miRNA_counts_DESeqDataSet.rds")
d0 <- dd[, dd$Dataset == "ZE"]
x123 <- read.delim("data/miRNA_counts_P11601_123.tsv")
stopifnot(identical(x123$miRNA, rownames(d0)))
v123 <- setNames(x123$P11601_123, x123$miRNA)

stopifnot(!anyNA(v123))
cat("P11601_123 total reads on the 962 rows:", sum(v123), "| on the 961 miRNAs:", sum(v123[rownames(d0) != "Unaligned"]), "| miRNAs detected:", sum(v123[rownames(d0) != "Unaligned"] > 0), "\n")
z6 <- colnames(d0)[d0$StageType == "ZE_6"]
cat("ZE_6 replicates for comparison, reads on 961 miRNAs:", paste(z6, colSums(counts(d0)[rownames(d0) != "Unaligned", z6])), "\n")

## Same fit as the deposited script
lv <- function(x) sub("^([A-Z]+)(.*)$", "\\1_\\2", x); mk <- function(x) make.names(x)
cc <- c("SD2_vs_SD1","SD3_vs_SD2","ZE4_vs_SD3","ZE5_vs_ZE4","ZE6_vs_ZE5","ZE7_vs_ZE6","ZE8-9_vs_ZE7","ZE10_vs_ZE8-9",
        "FG4_vs_SD3","FG5_vs_FG4","FG6_vs_FG5","FG7_vs_FG6","FG8-9_vs_FG7","FG10_vs_FG8-9")
fit <- function(cnt, stage) {
  d <- DESeqDataSetFromMatrix(cnt, data.frame(StageType = stage, row.names = colnames(cnt)), ~ 1)
  d <- estimateSizeFactors(d); cnt <- counts(d); ls <- sizeFactors(d) * exp(mean(log(colSums(cnt))))
  cnt <- cnt[rownames(cnt) != "Unaligned", ]
  grp <- droplevels(factor(stage)); y <- DGEList(cnt, group = grp, lib.size = ls)
  keep <- filterByExpr(y, group = grp); y <- y[keep, , keep.lib.sizes = TRUE]
  levels(grp) <- mk(levels(grp)); design <- model.matrix(~ 0 + grp); colnames(design) <- levels(grp)
  cm <- makeContrasts(contrasts = sapply(cc, function(z) { p <- strsplit(z, "_vs_")[[1]]; paste0(mk(lv(p[1])), "-", mk(lv(p[2]))) }), levels = design); colnames(cm) <- cc
  v <- voomWithQualityWeights(y, design, var.group = grp)
  f <- treat(contrasts.fit(lmFit(v, design), cm), fc = 2^0.5)
  list(calls = lapply(setNames(cc, cc), function(z) { t <- topTreat(f, coef = z, number = Inf, sort.by = "none")
         k <- t$adj.P.Val < 0.01; list(up = rownames(t)[k & t$logFC > 0], dn = rownames(t)[k & t$logFC < 0]) }),
       w = tapply(v$targets$sample.weights, grp, mean), nkeep = sum(keep)) }

base <- fit(counts(d0), as.character(d0$StageType))
cnt1 <- cbind(counts(d0), `Z6-Zem-P11601_123` = v123)
alt  <- fit(cnt1, c(as.character(d0$StageType), "ZE_6"))

## Positive check: the baseline refit must reproduce the deposited DE calls
dep_same <- sapply(cc, function(z) { o <- read.csv(file.path("results/miRNA_DE", paste0(z, "_miRresults.csv")))
  s <- o$miR[!is.na(o$padj) & o$padj < 0.01 & o$miR != "Unaligned"]
  setequal(s, c(base$calls[[z]]$up, base$calls[[z]]$dn)) })
cat("baseline refit reproduces the deposited ZE DE calls in", sum(dep_same), "of", length(cc), "comparisons\n")
if (!all(dep_same)) stop("the refit without P11601_123 differs from results/miRNA_DE")

tab <- do.call(rbind, lapply(cc, function(z) { b <- base$calls[[z]]; a <- alt$calls[[z]]
  bs <- c(b$up, b$dn); as <- c(a$up, a$dn)
  data.frame(comparison = z, up_base = length(b$up), down_base = length(b$dn), up_with123 = length(a$up), down_with123 = length(a$dn),
             lost = length(setdiff(bs, as)), gained = length(setdiff(as, bs)),
             direction_flips = length(intersect(b$up, a$dn)) + length(intersect(b$dn, a$up))) }))
print(tab, row.names = FALSE)
u <- function(L) unique(unlist(lapply(L, function(x) c(x$up, x$dn))))
ub <- u(base$calls); ua <- u(alt$calls)
cat("ZE-series union of DE miRNAs: base", length(ub), "| with 123", length(ua), "| lost", length(setdiff(ub, ua)), "| gained", length(setdiff(ua, ub)), "\n")
cat("miRNAs passing filterByExpr: base", base$nkeep, "| with 123", alt$nkeep, "\n")
cat("stage weights ZE_6: base", round(base$w["ZE_6"], 3), "| with 123", round(alt$w["ZE_6"], 3), "\n")
od <- "results/sensitivity_P11601_123"; dir.create(od, showWarnings = FALSE)
write.table(tab, file.path(od, "DE_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(stage = names(base$w), weight_base = round(base$w, 4), weight_with123 = round(alt$w[names(base$w)], 4)),
            file.path(od, "stage_weights.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
writeLines(c(paste("lost", setdiff(ub, ua)), paste("gained", setdiff(ua, ub))), file.path(od, "union_changes.txt"))
sessionInfo()
