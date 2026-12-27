## Novel miRNAs DE both at S2 to S3 (transfer to maturation medium) and at Zem8-9 to Zem10 (to dry seed), with their
## log2 fold changes at these transitions and at S5 to S6 (desiccation treatment) (Supplementary Figure S6).
## Inputs: results/miRNA_DE, results/miRNA_class.tsv (scripts/figure1_panel_data.R)
## Output: results/FigureS6_shared_novel_miRNAs.tsv
COMP <- c("SE3_vs_SE2", "SE6_vs_SE5", "ZE10_vs_ZE8-9")
d <- lapply(setNames(nm = COMP), function(k) { x <- read.csv(file.path("results/miRNA_DE", paste0(k, "_miRresults.csv")))
  x$DE <- !is.na(x$padj) & x$padj < 0.01 & abs(x$log2FoldChange) >= 0.5; x[x$miR != "Unaligned", ] })
cls <- read.delim("results/miRNA_class.tsv", stringsAsFactors = FALSE)
de <- function(k) d[[k]]$miR[d[[k]]$DE]
both <- intersect(de("SE3_vs_SE2"), de("ZE10_vs_ZE8-9"))
novel <- both[cls$class[match(both, cls$miR)] == "novel"]
out <- do.call(rbind, lapply(COMP, function(k) data.frame(comp = k, d[[k]][match(novel, d[[k]]$miR), c("miR", "log2FoldChange", "padj", "DE")])))
write.table(out[, c("miR", "comp", "log2FoldChange", "padj", "DE")], "results/FigureS6_shared_novel_miRNAs.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("shared miRNAs:", length(both), "| novel:", length(novel), "\n")
