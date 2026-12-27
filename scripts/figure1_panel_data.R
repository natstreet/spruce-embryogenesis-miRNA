## Data behind Figure 1 (also read by Supplementary Figures S2 and S4), and the class of each predicted sequence.
## Inputs: data/predicted_miRNA_catalogue.tsv, data/replicate_checked_sequences.tsv, data/miRNA_counts_all_sequences.tsv.gz,
##   data/miRNA_libraries_all.tsv, data/miRNA_counts_DESeqDataSet.rds, data/miRNA_vst_ZE.rds, data/miRNA_vst_SE.rds,
##   data/metadataZE_mRNA_miRNA.csv, data/metadataSE_mRNA_miRNA.csv
## Outputs: results/miRNA_class.tsv, results/figure1_panel_data.rds, a list with
##   f1a    the sequences that passed the replicate check: all, those that met the plant criteria, those with a
##          database match, and those detected in the zygotic (ZE) and somatic (SE) libraries
##   f1b    the retained miRNAs detected in each tissue (SD, FG, Zem, Sem = S1-S6, SDL = seedlings S7-S8)
##   focal  the 961 retained miRNAs
##   grp    library, tissue group and stage of the 68 libraries of the zygotic series and of S1-S6
##   vall   vst of the retained miRNAs in these libraries
## A sequence is detected when it has a non-zero count in at least one library.
suppressPackageStartupMessages(library(DESeq2))
cat0 <- read.delim("data/predicted_miRNA_catalogue.tsv", stringsAsFactors = FALSE, quote = "")
write.table(data.frame(miR = cat0$id, class = ifelse(is.na(cat0$annotation), "novel", cat0$annotation)),
            "results/miRNA_class.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

rc <- read.delim("data/replicate_checked_sequences.tsv", stringsAsFactors = FALSE)$miR
A <- read.delim("data/miRNA_counts_all_sequences.tsv.gz", check.names = FALSE, row.names = 1)
L <- read.delim("data/miRNA_libraries_all.tsv", stringsAsFactors = FALSE); L <- L[L$quantified, ]
seen <- function(M, lib) rowSums(M[, lib, drop = FALSE] > 0) > 0
ic <- cat0[match(rc, cat0$id), ]
f1a <- list(predicted = rc, `plant criteria` = rc[!is.na(ic$P_criteria) & ic$P_criteria == "Plant"],
            `database match` = rc[!is.na(ic$annotation)],
            ZE = rc[seen(A[rc, ], L$library[L$dataset == "ZE"])], SE = rc[seen(A[rc, ], L$library[L$dataset == "SE"])])

dds <- readRDS("data/miRNA_counts_DESeqDataSet.rds"); K <- counts(dds)
focal <- union(f1a$`plant criteria`, f1a$`database match`)
stopifnot(setequal(focal, setdiff(rownames(K), "Unaligned")))
stage <- as.integer(sub("^S", "", ifelse(dds$Dataset == "SE", as.character(dds$Stage), "0")))
tissue <- ifelse(dds$Dataset == "SE", ifelse(stage <= 6, "Sem", "SDL"), as.character(dds$Type))
f1b <- lapply(c(SD = "SD", FG = "FG", Zem = "ZE", Sem = "Sem", SDL = "SDL"), function(t) focal[seen(K[focal, ], tissue == t)])

vZ <- readRDS("data/miRNA_vst_ZE.rds"); vS <- readRDS("data/miRNA_vst_SE.rds")
mz <- read.csv("data/metadataZE_mRNA_miRNA.csv"); ms <- read.csv("data/metadataSE_mRNA_miRNA.csv")
mz <- mz[mz$miR_User_ID %in% colnames(vZ), ]; ms <- ms[ms$miR_User_ID %in% colnames(vS) & ms$Stage %in% 1:6, ]
grp <- rbind(data.frame(lib = mz$miR_User_ID, group = mz$Type, stage = as.character(mz$Stage), series = "ZE", tissue = mz$Type),
             data.frame(lib = ms$miR_User_ID, group = "Sem", stage = as.character(ms$Stage), series = "SE", tissue = "Sem"))
vall <- cbind(vS[focal, ms$miR_User_ID], vZ[focal, mz$miR_User_ID])
saveRDS(list(f1a = f1a, f1b = f1b, focal = focal, grp = grp, vall = vall), "results/figure1_panel_data.rds")
print(lengths(f1a)); print(lengths(f1b)); cat("retained miRNAs:", length(focal), "| libraries:", ncol(vall), "\n")
