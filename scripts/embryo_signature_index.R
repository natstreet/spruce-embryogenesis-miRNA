## Embryo signature index of each library (Supplementary Figure S5A).
## Index = mean centred vst of the Zem-enriched miRNAs minus that of the FG-enriched miRNAs. Each miRNA is centred on
## the mean of the stage means of its own dataset (15 zygotic groups; S1-S6), so values compare stages within a
## series and not levels between the series.
## Inputs: data/miRNA_vst_ZE.rds, data/miRNA_vst_SE.rds, data/metadataZE_mRNA_miRNA.csv,
##   data/metadataSE_mRNA_miRNA.csv, results/Zem_vs_FG_enrichment.tsv (scripts/TableS9_paired_Zem_FG.R)
## Output: results/embryo_signature_index.tsv
mz <- read.csv("data/metadataZE_mRNA_miRNA.csv"); ms <- read.csv("data/metadataSE_mRNA_miRNA.csv")
vZ <- readRDS("data/miRNA_vst_ZE.rds"); vS <- readRDS("data/miRNA_vst_SE.rds")
enr <- read.delim("results/Zem_vs_FG_enrichment.tsv", stringsAsFactors = FALSE)
emb <- enr$miR[enr$enriched_deseq == "Zem"]; fg <- enr$miR[enr$enriched_deseq == "FG"]
mz <- mz[mz$miR_User_ID %in% colnames(vZ), ]; ms <- ms[ms$miR_User_ID %in% colnames(vS) & ms$Stage %in% 1:6, ]
gz <- paste0(c(SD = "SD", ZE = "Zem", FG = "FG")[mz$Type], mz$Stage); gs <- paste0("S", ms$Stage)
index <- function(v, lib, g) {
  v <- v[c(emb, fg), lib]
  centre <- rowMeans(sapply(unique(g), function(s) rowMeans(v[, g == s, drop = FALSE])))
  v <- v - centre
  colMeans(v[emb, ]) - colMeans(v[fg, ])
}
iz <- index(vZ, mz$miR_User_ID, gz); is <- index(vS, ms$miR_User_ID, gs)
seed <- mz$Type == "SD"                                        # whole seeds contain both tissues and are not shown
out <- rbind(data.frame(series = "zygotic", tissue = ifelse(mz$Type == "ZE", "Zem", "FG"), stage = gz,
                        library = mz$miR_User_ID, index = iz)[!seed, ],
             data.frame(series = "somatic", tissue = "Sem", stage = gs, library = ms$miR_User_ID, index = is))
write.table(out, "results/embryo_signature_index.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(round(tapply(out$index, factor(out$stage, unique(out$stage)), mean), 2))
