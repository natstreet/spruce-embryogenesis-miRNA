## Supplementary Table S9: paired test of zygotic embryo (Zem) against female gametophyte (FG) for the 961
## retained miRNAs, with the abundance percentile of each miRNA in Zem, FG and somatic embryos (Sem, S1-S6).
## Inputs: data/miRNA_counts_DESeqDataSet.rds, data/miRNA_vst_ZE.rds, data/miRNA_vst_SE.rds,
##   data/metadataZE_mRNA_miRNA.csv, data/metadataSE_mRNA_miRNA.csv, data/replicate_checked_sequences.tsv,
##   data/predicted_miRNA_catalogue.tsv
## Output: results/Zem_vs_FG_enrichment.tsv
##
## Zem and FG libraries of stages 4 to 10 that were dissected from the same seeds form a pair. The model is
## ~ pair + tissue on counts (DESeq2, Wald test, no fold-change threshold), with size factors estimated from the
## 961 miRNAs in the paired libraries. A positive log2 fold change means higher abundance in Zem.
## Zem-enriched: BH-adjusted p < 0.01 and log2 fold change >= 1; FG-enriched: <= -1; all others: ns.
## Percentile: rank of the mean vst over the libraries of the tissue, divided by the number of miRNAs.
suppressPackageStartupMessages(library(DESeq2))
ALPHA <- 0.01; LFC <- 1

rc <- read.delim("data/replicate_checked_sequences.tsv", stringsAsFactors = FALSE)
dds <- readRDS("data/miRNA_counts_DESeqDataSet.rds")
K <- counts(dds)
miR <- rc$miR[rc$miR %in% rownames(K)]
stopifnot(length(miR) == nrow(K) - 1, !"Unaligned" %in% miR)      # the count matrix has one extra row, Unaligned

mz <- read.csv("data/metadataZE_mRNA_miRNA.csv"); ms <- read.csv("data/metadataSE_mRNA_miRNA.csv")
vZ <- readRDS("data/miRNA_vst_ZE.rds"); vS <- readRDS("data/miRNA_vst_SE.rds")
mz <- mz[mz$miR_User_ID %in% colnames(vZ), ]

## the embryo and gametophyte libraries of a pair share the stage and the seed sample (column lincRNA_ID)
p <- mz[mz$Type %in% c("ZE", "FG"), ]
p$pair <- gsub("-", ".", paste(p$Stage, p$lincRNA_ID, sep = "_"))
p <- p[p$pair %in% names(which(table(p$pair) == 2)), ]
stopifnot(all(tapply(p$Type, p$pair, function(x) setequal(x, c("ZE", "FG")))))

lib <- as.character(dds$sampleName)
cnt <- K[miR, match(p$miR_User_ID, lib)]
stopifnot(!anyNA(match(p$miR_User_ID, lib)))
cd <- data.frame(pair = factor(p$pair), tissue = relevel(factor(ifelse(p$Type == "ZE", "Zem", "FG")), ref = "FG"),
                 row.names = colnames(cnt))
d <- DESeqDataSetFromMatrix(cnt, cd, ~ pair + tissue)
d <- DESeq(d, quiet = TRUE)
r <- as.data.frame(results(d, contrast = c("tissue", "Zem", "FG"), alpha = ALPHA))

pct <- function(v, l) { x <- rowMeans(v[miR, l]); rank(x) / length(x) }
cat0 <- read.delim("data/predicted_miRNA_catalogue.tsv", stringsAsFactors = FALSE, na.strings = c("NA", ""))
sig <- !is.na(r$padj) & r$padj < ALPHA
out <- data.frame(miR = miR, r[miR, c("baseMean", "log2FoldChange", "lfcSE", "stat", "pvalue", "padj")],
                  enriched_deseq = ifelse(sig & r$log2FoldChange >= LFC, "Zem", ifelse(sig & r$log2FoldChange <= -LFC, "FG", "ns")),
                  pct_Zem = pct(vZ, mz$miR_User_ID[mz$Type == "ZE"]),
                  pct_FG  = pct(vZ, mz$miR_User_ID[mz$Type == "FG"]),
                  pct_Sem = pct(vS, ms$miR_User_ID[ms$Stage <= 6 & ms$miR_User_ID %in% colnames(vS)]),
                  family = cat0$family[match(miR, cat0$id)])
write.table(out, "results/Zem_vs_FG_enrichment.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("pairs:", nlevels(cd$pair), "| miRNAs:", nrow(out), "| with adjusted p-value:", sum(!is.na(out$padj)), "\n")
print(table(out$enriched_deseq))
