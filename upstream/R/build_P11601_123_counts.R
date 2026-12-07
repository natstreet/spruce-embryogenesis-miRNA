## Builds data/miRNA_counts_P11601_123.tsv: read counts of the unpaired zygotic embryo library P11601_123
## (labelled PabB5C3_ZE_MIR1; stage uncertain) on the 961 retained miRNAs plus the Unaligned row, in the row
## order of data/miRNA_counts_DESeqDataSet.rds. Rows not retained (including the count file's own Unaligned row)
## are summed into Unaligned, the rule used for the deposited counts. Reads the per-library count files of the
## upstream pipeline (results/bowtie/<library>_count.txt); run from the unpacked deposit with that folder as argument.
args <- commandArgs(trailingOnly = TRUE); B <- args[1]; out <- args[2]
suppressPackageStartupMessages(library(DESeq2))
dd <- readRDS("data/miRNA_counts_DESeqDataSet.rds"); d0 <- dd[, dd$Dataset == "ZE"]
kept <- setdiff(rownames(d0), "Unaligned")
rd <- function(id) { x <- read.delim(file.path(B, paste0(id, "_count.txt")), header = FALSE, row.names = 1)
  v <- setNames(x[[1]], rownames(x)); out <- c(v[kept], Unaligned = sum(v[!names(v) %in% kept])); out[rownames(d0)] }
## Control: the same rule must rebuild the deposited counts of every ZE library exactly
ctrl <- sapply(colnames(d0), function(s) { v <- rd(d0$sample[colnames(d0) == s]); !anyNA(v) && all(v == counts(d0)[, s]) })
cat("control: ZE libraries rebuilt exactly:", sum(ctrl), "of", length(ctrl), "\n")
if (!all(ctrl)) stop("CONTROL FAILED")
v <- rd("P11601_123"); stopifnot(!anyNA(v), length(v) == nrow(d0))
write.table(data.frame(miRNA = rownames(d0), P11601_123 = as.integer(v)), out, sep = "\t", quote = FALSE, row.names = FALSE)
## Context: share of reads in the Unaligned row, per ZE library and for P11601_123
fr <- counts(d0)["Unaligned", ] / colSums(counts(d0))
cat("Unaligned share, ZE libraries: min", round(min(fr), 3), "median", round(median(fr), 3), "max", round(max(fr), 3), "\n")
cat("Unaligned share, ZE_6 libraries:", paste(names(fr)[d0$StageType == "ZE_6"], round(fr[d0$StageType == "ZE_6"], 3)), "\n")
cat("Unaligned share, P11601_123:", round(v["Unaligned"] / sum(v), 3), "| reads on 961 miRNAs:", sum(v[kept]), "\n")
cat("ZE libraries with fewer reads on the 961 miRNAs than P11601_123:", sum(colSums(counts(d0)[kept, ]) < sum(v[kept])), "of", ncol(d0), "\n")
