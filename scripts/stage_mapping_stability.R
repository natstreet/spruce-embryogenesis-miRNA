## Stability of the stage mapping of Figure 5 (values quoted in Methods S1).
## (1) The mapping is repeated for each somatic replicate library against the zygotic stage means.
## (2) Features (961 miRNAs; 5,000 mRNAs) are resampled with replacement 2,000 times. For each somatic stage, the
##     script counts how often each zygotic group is the best match, among all 15 groups and among the six zygotic
##     embryo stages, and gives the 95% interval of two differences between correlations:
##     rho(S5, Zem10) - rho(S5, Zem6) and rho(S6, FG8-9) - rho(S6, Zem10).
## (3) The difference rho(S5, Zem10) - rho(S5, Zem6) for the targets of the supported pairs is compared with 500 random
##     sets of the same number of genes, drawn from the genes expressed in both datasets.
## The mapping rule is that of scripts/stage_mapping_miRNA.R and scripts/stage_mapping_mRNA.R.
## Inputs: data/miRNA_vst_*.rds, data/mRNA_vst_*.rds, data/metadata*_mRNA_miRNA.csv,
##   data/replicate_checked_sequences.tsv, results/supported_target_pairs_annotated.tsv
## Outputs: results/stage_mapping_replicates.tsv, results/stage_mapping_resampling_best_match.tsv,
##   results/stage_mapping_resampling_differences.tsv
set.seed(1); N <- 2000; N_SETS <- 500
ZEM <- paste0("Zem", c(4:7, "8-9", 10)); ZE_ORDER <- c("SD1", "SD2", "SD3", ZEM, paste0("FG", c(4:7, "8-9", 10)))
SEL <- paste0("S", 1:6)
mz <- read.csv("data/metadataZE_mRNA_miRNA.csv"); ms <- read.csv("data/metadataSE_mRNA_miRNA.csv")
mz$grp <- paste0(c(SD = "SD", ZE = "Zem", FG = "FG")[mz$Type], mz$Stage); ms$grp <- paste0("S", ms$Stage)
smean <- function(X, g, lev) sapply(lev, function(l) rowMeans(X[, g == l, drop = FALSE]))
layer <- function(z, s, idz, ids) {            # stage means centred per feature, and centred somatic libraries
  gs <- ms$grp[match(colnames(s), ms[[ids]])]
  Zm <- smean(z, mz$grp[match(colnames(z), mz[[idz]])], ZE_ORDER); Sm <- smean(s, gs, SEL)
  keep <- gs %in% SEL
  list(Zm = Zm, Sm = Sm, Z = Zm - rowMeans(Zm), S = Sm - rowMeans(Sm), L = s[, keep] - rowMeans(Sm), g = gs[keep])
}
sub <- function(x, i) { x[c("Zm", "Sm", "Z", "S", "L")] <- lapply(x[c("Zm", "Sm", "Z", "S", "L")], function(m) m[i, ]); x }

rc <- read.delim("data/replicate_checked_sequences.tsv", stringsAsFactors = FALSE)
a <- readRDS("data/miRNA_vst_ZE.rds"); b <- readRDS("data/miRNA_vst_SE.rds"); miR <- rc$miR[rc$miR %in% rownames(a)]
mi <- layer(a[miR, ], b[miR, ], "miR_User_ID", "miR_User_ID")
ga <- readRDS("data/mRNA_vst_ZE.rds"); gb <- readRDS("data/mRNA_vst_SE.rds"); colnames(gb) <- base::sub("_S\\d+$", "", colnames(gb))
stopifnot(identical(rownames(ga), rownames(gb)))
g <- layer(ga, gb, "SampleID", "SampleID")
g <- sub(g, rowMeans(g$Zm) > 1 & rowMeans(g$Sm) > 1)                    # genes expressed in both datasets
score <- apply(g$Z, 1, var) + apply(g$S, 1, var)
D <- list(miRNA = mi, mRNA = sub(g, order(score, decreasing = TRUE)[1:5000]))
rho <- function(x, y) cor(x, y, method = "spearman")
best <- function(M) colnames(M)[max.col(M, ties.method = "first")]

## (1) single replicate libraries
rep_tab <- do.call(rbind, lapply(names(D), function(l) { x <- D[[l]]; M <- rho(x$L, x$Z)
  data.frame(layer = l, stage = x$g, library = rownames(M), best_all = best(M), best_Zem = best(M[, ZEM]), round(M, 4), check.names = FALSE) }))
rep_tab <- rep_tab[order(match(rep_tab$layer, names(D)), rep_tab$stage), ]
write.table(rep_tab, "results/stage_mapping_replicates.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

## (2) resampled features
diffs <- function(M) c("S5: Zem10 - Zem6" = M["S5", "Zem10"] - M["S5", "Zem6"], "S6: FG8-9 - Zem10" = M["S6", "FG8-9"] - M["S6", "Zem10"])
bm <- df <- NULL
for (l in names(D)) { x <- D[[l]]; n <- nrow(x$Z)
  R <- replicate(N, { i <- sample.int(n, replace = TRUE); rho(x$S[i, ], x$Z[i, ]) }); M0 <- rho(x$S, x$Z)
  for (s in SEL) for (set in c("all groups", "zygotic embryo stages")) { cols <- if (set == "all groups") ZE_ORDER else ZEM
    b1 <- table(factor(apply(R[s, cols, ], 2, function(v) cols[which.max(v)]), cols)); b1 <- b1[b1 > 0]
    bm <- rbind(bm, data.frame(layer = l, stage = s, compared_with = set, observed_best = best(M0[s, cols, drop = FALSE]),
                               best_match = names(b1), percent_of_resamples = 100 * as.vector(b1) / N)) }
  d <- apply(R, 3, diffs); q <- apply(d, 1, quantile, c(.025, .975))
  df <- rbind(df, data.frame(set = l, n_features = n, difference = rownames(d), observed = diffs(M0), low_2.5 = q[1, ], high_97.5 = q[2, ],
                             interval = paste(N, "resamples of the features"))) }
write.table(bm, "results/stage_mapping_resampling_best_match.tsv", sep = "\t", quote = FALSE, row.names = FALSE)

## (3) targets of the supported pairs against random gene sets
tg <- intersect(unique(read.delim("results/supported_target_pairs_annotated.tsv", quote = "")$target), rownames(g$Z))
d5 <- function(i) diffs(rho(g$S[i, ], g$Z[i, ]))[1]
rnd <- replicate(N_SETS, d5(sample.int(nrow(g$Z), length(tg)))); q <- quantile(rnd, c(.025, .975))
df <- rbind(df, data.frame(set = "targets of supported pairs", n_features = length(tg), difference = "S5: Zem10 - Zem6", observed = d5(tg),
                           low_2.5 = q[1], high_97.5 = q[2], interval = paste(N_SETS, "random gene sets of the same size")))
num <- c("observed", "low_2.5", "high_97.5"); df[num] <- round(df[num], 4)
write.table(df, "results/stage_mapping_resampling_differences.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(df, row.names = FALSE); print(bm[bm$stage %in% c("S3", "S5", "S6"), ], row.names = FALSE)
print(rep_tab[rep_tab$stage %in% c("S5", "S6"), 1:5], row.names = FALSE)
