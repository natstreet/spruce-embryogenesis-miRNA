## miR159 and its GAMYB targets (Figure 6C).
## Inputs: data/predicted_target_pairs.tsv, data/predicted_miRNA_catalogue.tsv, data/target_gene_descriptions.tsv.gz,
##   results/target_pair_support_flags.tsv, results/Zem_vs_FG_enrichment.tsv,
##   data/miRNA_vst_*.rds, data/mRNA_vst_*.rds, data/metadata*_mRNA_miRNA.csv
## Outputs: results/miR159_MYB_pairs.tsv: the predicted pairs of the miR159 family with GAMYB genes, the comparisons with
##     DE in opposite directions (opp_in), the tissue enrichment of the miRNA, and the Pearson correlation (r) and its
##     nominal p-value in the somatic (SE), SD+Zem (SDZE) and SD+FG (SDFG) libraries
##   results/miR159_GAMYB_vst_per_library.tsv: vst in each library of the zygotic series (seed and embryo) and of
##     S1-S6, for the mean of the Zem-enriched miR159 members and for each GAMYB gene, centred on the mean of the
##     stage means of the series
rd <- function(f) read.delim(f, stringsAsFactors = FALSE, quote = "")
cat0 <- rd("data/predicted_miRNA_catalogue.tsv"); desc <- rd("data/target_gene_descriptions.tsv.gz")
fam <- cat0$id[vapply(strsplit(cat0$family, "|", fixed = TRUE), function(x) "miR159" %in% x, NA)]
gamyb <- desc$gene[desc$eggnog_preferred_name %in% "GAMYB"]
tp <- rd("data/predicted_target_pairs.tsv"); tp <- tp[tp$miRNA %in% fam & tp$target %in% gamyb, c("miRNA", "target")]
key <- function(x) paste(x$miRNA, x$target)
fl <- rd("results/target_pair_support_flags.tsv"); enr <- rd("results/Zem_vs_FG_enrichment.tsv")
di <- match(tp$target, desc$gene)
pairs <- data.frame(tp, desc = desc$eggnog_preferred_name[di], desc2 = desc$eggnog_description[di],
                    opp_in = fl$opposite_DE_comparisons[match(key(tp), key(fl))],
                    zem_enriched = enr$enriched_deseq[match(tp$miRNA, enr$miR)])

mz <- read.csv("data/metadataZE_mRNA_miRNA.csv"); ms <- read.csv("data/metadataSE_mRNA_miRNA.csv")
vZ <- readRDS("data/miRNA_vst_ZE.rds"); vS <- readRDS("data/miRNA_vst_SE.rds")
gZ <- readRDS("data/mRNA_vst_ZE.rds"); gS <- readRDS("data/mRNA_vst_SE.rds"); colnames(gS) <- sub("_S\\d+$", "", colnames(gS))
mz <- mz[mz$miR_User_ID %in% colnames(vZ), ]; ms <- ms[ms$miR_User_ID %in% colnames(vS) & ms$Stage %in% 1:6, ]
ct <- function(vm, vg, m) t(mapply(function(a, b) { x <- cor.test(vm[a, m$miR_User_ID], vg[b, m$SampleID]); c(x$estimate, x$p.value) }, tp$miRNA, tp$target))
series <- list(SE = ct(vS, gS, ms), SDZE = ct(vZ, gZ, mz[mz$Type != "FG", ]), SDFG = ct(vZ, gZ, mz[mz$Type != "ZE", ]))
for (s in names(series)) pairs[paste0(c("r", "p"), s)] <- list(series[[s]][, 1], series[[s]][, 2])
write.table(pairs, "results/miR159_MYB_pairs.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

mz <- mz[mz$Type != "FG", ]
members <- enr$miR[enr$miR %in% fam & enr$enriched_deseq == "Zem"]; genes <- intersect(gamyb, pairs$target)
one <- function(series, m, stage, vm, vg) {
  X <- rbind(miR159 = colMeans(vm[members, m$miR_User_ID]), vg[genes, m$SampleID])
  X <- X - rowMeans(sapply(unique(stage), function(s) rowMeans(X[, stage == s, drop = FALSE])))
  data.frame(series = series, feature = rep(rownames(X), ncol(X)), library = rep(m$miR_User_ID, each = nrow(X)),
             stage = rep(stage, each = nrow(X)), value = as.vector(X))
}
out <- rbind(one("Zygotic series", mz, paste0(ifelse(mz$Type == "SD", "SD", "Zem"), mz$Stage), vZ, gZ),
             one("Somatic series", ms, paste0("S", ms$Stage), vS, gS))
write.table(out, "results/miR159_GAMYB_vst_per_library.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
cat("pairs:", nrow(pairs), "| GAMYB genes:", length(genes), "| Zem-enriched miR159 members:", length(members), "\n")
