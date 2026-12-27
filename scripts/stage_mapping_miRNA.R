## Stage mapping of the miRNA profiles (Figure 5, upper panel).
## Rule: average vst per stage; centre each of the 961 retained miRNAs within each dataset; Spearman correlation of
## each SE stage with each ZE group.
## Inputs: data/miRNA_vst_ZE.rds, data/miRNA_vst_SE.rds, data/metadataZE_mRNA_miRNA.csv,
##   data/metadataSE_mRNA_miRNA.csv, data/replicate_checked_sequences.tsv
## Output: results/stage_mapping_miRNA.tsv
a <- readRDS("data/miRNA_vst_ZE.rds"); b <- readRDS("data/miRNA_vst_SE.rds")
mz <- read.csv("data/metadataZE_mRNA_miRNA.csv"); ms <- read.csv("data/metadataSE_mRNA_miRNA.csv")
rc <- read.delim("data/replicate_checked_sequences.tsv", stringsAsFactors = FALSE)
miR <- rc$miR[rc$miR %in% rownames(a)]
mz$grp <- paste0(c(SD = "SD", ZE = "Zem", FG = "FG")[mz$Type], mz$Stage); ms$grp <- paste0("S", ms$Stage)
ZE_ORDER <- c("SD1", "SD2", "SD3", paste0("Zem", c(4:7, "8-9", 10)), paste0("FG", c(4:7, "8-9", 10)))
SEL <- paste0("S", 1:6)
smean <- function(X, g, lev) sapply(lev, function(l) rowMeans(X[, g == l, drop = FALSE]))
Zm <- smean(a[miR, ], mz$grp[match(colnames(a), mz$miR_User_ID)], ZE_ORDER)
Sm <- smean(b[miR, ], ms$grp[match(colnames(b), ms$miR_User_ID)], SEL)
M <- cor(Sm - rowMeans(Sm), Zm - rowMeans(Zm), method = "spearman")
write.table(data.frame(SE = rownames(M), round(M, 6), check.names = FALSE),
            "results/stage_mapping_miRNA.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("miRNAs:", length(miR), "\n")
