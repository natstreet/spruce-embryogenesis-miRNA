## Counts behind the miRNA catalogue numbers of the article, from the deposited full count table:
## replicate-checked sequences (a sequence passes when, in at least one stage group, it has a non-zero count in all
## replicates of groups with fewer than four replicates, in three of four, or in four of more than four; libraries of the
## replicate check only), their split by series (non-zero count in any library of the series, seedlings included),
## the novel sequences among them, the reads of the removed low-read library on the 961 retained miRNAs, and the
## catalogue sequences predicted only from libraries that were not quantified (counting predictions of either arm, and
## counting mature-arm predictions only; the catalogue holds both arms).
## Inputs: data/miRNA_counts_all_sequences.tsv.gz, data/miRNA_libraries_all.tsv, data/replicate_checked_sequences.tsv,
##   data/predicted_sequences_by_library.tsv.gz, data/predicted_miRNA_catalogue.tsv. Output: results/catalogue_counts.tsv
ct <- read.delim(gzfile("data/miRNA_counts_all_sequences.tsv.gz"), check.names = FALSE, stringsAsFactors = FALSE)
cm <- as.matrix(ct[ct$sequence_id != "Unaligned", -1]); rownames(cm) <- ct$sequence_id[ct$sequence_id != "Unaligned"]
catalogue <- read.delim("data/predicted_miRNA_catalogue.tsv", stringsAsFactors = FALSE)$id
cat("count-table rows that are not catalogue sequences:", paste(setdiff(rownames(cm), catalogue), collapse = " "), "\n")
lib <- read.delim("data/miRNA_libraries_all.tsv", stringsAsFactors = FALSE)
rc <- read.delim("data/replicate_checked_sequences.tsv", stringsAsFactors = FALSE)
L <- lib[lib$in_replicate_check, ]; x <- cm[, L$library]
nrep <- table(L$stage_group); acc <- ifelse(nrep < 4, nrep, ifelse(nrep == 4, 3, 4))
pass <- sapply(names(nrep), function(g) rowSums(x[, L$library[L$stage_group == g], drop = FALSE] > 0) >= acc[[g]])
repc <- rownames(x)[rowSums(pass) > 0]
cat("replicate check: stage groups", length(nrep), "| libraries", nrow(L), "| replicates per group:", paste(names(nrep), nrep, collapse = ", "), "\n")
cat("control: same set as data/replicate_checked_sequences.tsv:", setequal(repc, rc$miR), "\n")
inS <- rowSums(x[repc, L$library[L$dataset == "SE"], drop = FALSE]) > 0; inZ <- rowSums(x[repc, L$library[L$dataset == "ZE"], drop = FALSE]) > 0
nov <- repc %in% rc$miR[rc$class == "novel"]
lowread <- lib$library[lib$user_id %in% "Pab738_2_FMG_MIR1"]
focal <- rc$miR[rc$focal %in% c(TRUE, "TRUE")]
pr <- read.delim(gzfile("data/predicted_sequences_by_library.tsv.gz"), stringsAsFactors = FALSE)
pr$quantified <- lib$quantified[match(pr$library, lib$library)]
only <- function(libs, x = pr) { s <- tapply(x$library, x$sequence_id, function(l) all(l %in% libs)); names(s)[s] }
prm <- pr[pr$arm == "mature", ]
unpaired_ze <- lib$library[lib$dataset == "ZE" & !lib$quantified & lib$library != lowread & !(lib$user_id %in% "Pab738_2_FMG_MIR1")]
res <- data.frame(quantity = c("catalogue sequences", "replicate-checked", "replicate-checked, both series", "replicate-checked, ZE only",
    "replicate-checked, SE only", "novel among replicate-checked", "novel, expressed in ZE", "novel, expressed in SE",
    "reads of the removed low-read library on the 961 retained miRNAs", "retained (focal) miRNAs",
    "catalogue sequences predicted only from the low-read library", "catalogue sequences predicted only from unquantified ZE libraries other than the low-read one",
    "catalogue sequences predicted only from unquantified libraries (any)",
    "mature-arm predictions only from the low-read library", "mature-arm predictions only from unquantified ZE libraries other than the low-read one",
    "distinct sequences predicted as the mature arm", "distinct sequences predicted as the star arm only"),
  value = c(sum(rownames(cm) %in% catalogue), length(repc), sum(inS & inZ), sum(inZ & !inS), sum(inS & !inZ), sum(nov), sum(nov & inZ), sum(nov & inS),
    sum(cm[focal, lowread]), length(focal), length(only(lowread)), length(only(unpaired_ze)), length(only(lib$library[!lib$quantified])),
    length(only(lowread, prm)), length(only(unpaired_ze, prm)), length(unique(prm$sequence_id)), length(setdiff(unique(pr$sequence_id), prm$sequence_id))))
cat("low-read library:", lowread, "| unquantified ZE libraries other than it:", paste(unpaired_ze, collapse = " "), "\n")
cat("catalogue sequences with no prediction record:", sum(!catalogue %in% pr$sequence_id), "\n")
write.table(res, "results/catalogue_counts.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(res, row.names = FALSE)
