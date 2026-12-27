## Supplementary Table S10: predicted miRNA-target pairs with expression support, and their annotation.
## Inputs: data/predicted_target_pairs.tsv, results/miRNA_DE, results/mRNA_DE_names_voomQWB.rds,
##   results/target_pair_correlations.tsv (scripts/correlation_support.R), data/predicted_miRNA_catalogue.tsv,
##   data/target_gene_annotation.tsv.gz
## Outputs: results/target_pair_support_flags.tsv, results/supported_target_pairs_annotated.tsv (Table S10),
##   results/supported_pair_family_TableS10.tsv
##
## A pair is supported when (1) the miRNA and the mRNA were differentially expressed (DE) in opposite directions in
## the same comparison of adjacent stages, or (2) they were negatively correlated (BH-adjusted p < 0.05) in the
## somatic (Sem), SD+Zem or SD+FG libraries. miRNAs are DE at BH-adjusted p < 0.01 and |log2 fold change| >= 0.5.
## isSE and isZE say whether the support came from the somatic or from the zygotic series.
tp <- read.delim("data/predicted_target_pairs.tsv", stringsAsFactors = FALSE)
co <- read.delim("results/target_pair_correlations.tsv", stringsAsFactors = FALSE)
stopifnot(identical(tp$miRNA, co$miRNA), identical(tp$target, co$target), !anyDuplicated(tp[, c("miRNA", "target")]))

## comparisons in developmental order, zygotic series first
COMP <- c("SD2_vs_SD1", "SD3_vs_SD2", "ZE4_vs_SD3", "ZE5_vs_ZE4", "ZE6_vs_ZE5", "ZE7_vs_ZE6", "ZE8-9_vs_ZE7",
          "ZE10_vs_ZE8-9", "FG4_vs_SD3", "FG5_vs_FG4", "FG6_vs_FG5", "FG7_vs_FG6", "FG8-9_vs_FG7", "FG10_vs_FG8-9",
          "SE2_vs_SE1", "SE3_vs_SE2", "SE4_vs_SE3", "SE5_vs_SE4", "SE6_vs_SE5")
f <- file.path("results/miRNA_DE", paste0(COMP, "_miRresults.csv")); stopifnot(file.exists(f))
mi <- lapply(setNames(f, COMP), function(x) { x <- read.csv(x)
  x <- x[!is.na(x$padj) & x$padj < 0.01 & abs(x$log2FoldChange) >= 0.5, ]
  list(up = x$miR[x$log2FoldChange > 0], dn = x$miR[x$log2FoldChange < 0]) })
nm <- readRDS("results/mRNA_DE_names_voomQWB.rds"); stopifnot(COMP %in% names(nm$up), COMP %in% names(nm$dn))

## one logical matrix (pairs x comparisons) for each combination of directions
hit <- function(a, b) sapply(COMP, function(k) tp$miRNA %in% mi[[k]][[a]] & tp$target %in% nm[[b]][[k]])
H <- list(miRNA_up_mRNA_dn = hit("up", "dn"), miRNA_dn_mRNA_up = hit("dn", "up"),
          miRNA_up_mRNA_up = hit("up", "up"), miRNA_dn_mRNA_dn = hit("dn", "dn"))
opp <- H$miRNA_up_mRNA_dn | H$miRNA_dn_mRNA_up
neg <- sapply(c(Sem = "SE", SDZem = "SDZE", SDFG = "SDFG"), function(s) {
  r <- co[[paste0("cor", s)]]; p <- co[[paste0("padj", s)]]; !is.na(r) & r < 0 & !is.na(p) & p < 0.05 })
somatic <- grepl("^SE", COMP)
isSE <- rowSums(opp[, somatic]) > 0 | neg[, "Sem"]
isZE <- rowSums(opp[, !somatic]) > 0 | neg[, "SDZem"] | neg[, "SDFG"]
k <- which(isSE | isZE)

## labels of the comparisons of pair i in which one of two direction matrices is TRUE, joined by commas
join <- function(x) paste(x, collapse = ",")
lab <- function(a, b, i) { w <- which(H[[a]][i, ] | H[[b]][i, ])
  join(paste0(COMP[w], "_", ifelse(H[[a]][i, w], a, b), recycle0 = TRUE)) }
sem <- function(x) gsub("SE", "Sem", gsub("ZE", "Zem", x))      # stage names of the article
selComp <- sapply(k, function(i) join(COMP[opp[i, ]]))
oppositeDE <- sapply(k, function(i) sem(lab("miRNA_up_mRNA_dn", "miRNA_dn_mRNA_up", i)))
sameDE <- sapply(k, function(i) lab("miRNA_up_mRNA_up", "miRNA_dn_mRNA_dn", i))
negCor <- sapply(k, function(i) join(colnames(neg)[neg[i, ]]))

flags <- data.frame(tp[k, c("miRNA", "target")], opposite_DE_comparisons = ifelse(selComp == "", NA, selComp),
                    isSE = isSE[k], isZE = isZE[k])
write.table(flags, "results/target_pair_support_flags.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

cat0 <- read.delim("data/predicted_miRNA_catalogue.tsv", stringsAsFactors = FALSE, quote = "")
gene <- read.delim("data/target_gene_annotation.tsv.gz", stringsAsFactors = FALSE, quote = "")
m <- cat0[match(tp$miRNA[k], cat0$id), ]; g <- gene[match(tp$target[k], gene$gene), names(gene) != "gene"]
out <- data.frame(tp[k, c("miRNA", "target")], selComp, oppositeDE, sameDE, negCorCoeff = negCor,
                  miRNA_seq = m$sequence, P_criteria = m$P_criteria, annotation = m$annotation,
                  known_miRNA_id = m$description, known_miRNA_seq = m$knownSeq,
                  family = m$family, identity = m$identity, arm = m$arm, g)
write.table(out, "results/supported_target_pairs_annotated.tsv", sep = "\t", quote = FALSE, row.names = FALSE, na = "")
write.table(out[, c("miRNA", "target", "family")], "results/supported_pair_family_TableS10.tsv", sep = "\t",
            quote = FALSE, row.names = FALSE, na = "")
cat("supported pairs:", length(k), "| opposite DE:", sum(selComp != ""), "| negative correlation:", sum(negCor != ""),
    "| somatic:", sum(isSE), "| zygotic:", sum(isZE), "\n")
