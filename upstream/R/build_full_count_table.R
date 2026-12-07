## Builds three deposit files from the upstream pipeline outputs (run from the deposit root):
##   data/miRNA_counts_all_sequences.tsv.gz  read counts of all predicted mature sequences plus the Unaligned row in all
##                                           sequenced small RNA libraries (the bowtie count table of the pipeline)
##   data/miRNA_libraries_all.tsv            every library in that table: dataset, stage group used by the replicate
##                                           check (as in upstream/R/two-tier_post_miRDP2_BioQA_repCheck.Rmd), whether it was
##                                           in the replicate check, and whether it was quantified
##   data/predicted_sequences_by_library.tsv.gz  for each catalogue sequence, the libraries in which miRDP2 predicted it
##                                           (as the mature or the star arm)
## Usage: Rscript upstream/R/build_full_count_table.R <pipeline results dir> <sample sheet dir>
args <- commandArgs(trailingOnly = TRUE); RES <- args[1]; DOC <- args[2]
lowQual <- c("PabK14-03SM_SR1", "PabK14-03RO_SR2", "Pab738_2_FMG_MIR1")   # removed before the replicate check (Rmd)

## count table: columns are paths; keep the library ID
ct <- read.delim(file.path(RES, "bowtie/count_DE.txt"), check.names = FALSE, stringsAsFactors = FALSE)
colnames(ct)[-1] <- sub("_count$", "", basename(colnames(ct)[-1])); colnames(ct)[1] <- "sequence_id"
cat("count table:", nrow(ct), "rows x", ncol(ct) - 1, "libraries | Unaligned rows:", sum(ct$sequence_id == "Unaligned"), "\n")
stopifnot(!anyDuplicated(ct$sequence_id), !anyDuplicated(colnames(ct)))

## sample sheets as read in the Rmd
se <- read.delim(file.path(DOC, "metadata_SE.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
se <- se[!grepl("-unk", se$stage), ]
se <- data.frame(library = se$NGI_ID, user_id = se$User_ID, dataset = "SE", stage_group = sub("^S", "SE_", se$stage))
ze <- read.csv(file.path(DOC, "metadataZE_mRNA_miRNA.csv"), stringsAsFactors = FALSE)
ze <- ze[!is.na(ze$miR_NGI_ID) & ze$miR_NGI_ID != "", ]
ze <- data.frame(library = ze$miR_NGI_ID, user_id = ze$miR_User_ID, dataset = "ZE", stage_group = paste0(ze$Type, "_", ze$Stage))
sh <- rbind(se, ze); stopifnot(!anyDuplicated(sh$library))
lib <- data.frame(library = colnames(ct)[-1])
lib <- merge(lib, sh, by = "library", all.x = TRUE, sort = FALSE)
lib$in_sample_sheet <- !is.na(lib$user_id)
lib$in_replicate_check <- lib$in_sample_sheet & !lib$user_id %in% lowQual
## quantified = present in the deposited count matrix
dep <- read.delim("data/miRNA_library_metadata.tsv", stringsAsFactors = FALSE)
lib$quantified <- lib$library %in% dep$sample
lib$deposited_name <- dep$library[match(lib$library, dep$sample)]
lib$dataset[is.na(lib$dataset)] <- ifelse(grepl("^P7854", lib$library[is.na(lib$dataset)]), "SE", "ZE")
lib <- lib[match(colnames(ct)[-1], lib$library), ]
cat("libraries:", nrow(lib), "| in sample sheets:", sum(lib$in_sample_sheet), "| in replicate check:", sum(lib$in_replicate_check),
    "| quantified:", sum(lib$quantified), "\n")
cat("not in sample sheets:", paste(lib$library[!lib$in_sample_sheet], collapse = " "), "\n")
cat("in sample sheets but removed as low quality:", paste(lib$library[lib$in_sample_sheet & !lib$in_replicate_check], lib$user_id[lib$in_sample_sheet & !lib$in_replicate_check]), "\n")
cat("in replicate check but not quantified:", paste(lib$library[lib$in_replicate_check & !lib$quantified], collapse = " "), "\n")

## control: the quantified libraries' counts on the deposited rows must equal the deposited count matrix
dc <- read.delim("data/miRNA_counts.tsv", check.names = FALSE, stringsAsFactors = FALSE)
kept <- setdiff(dc$miRNA, "Unaligned")
ok <- sapply(dep$library, function(L) { s <- dep$sample[dep$library == L]; v <- setNames(ct[[s]], ct$sequence_id)
  rebuilt <- c(Unaligned = sum(v[!names(v) %in% kept]), v[kept]); all(rebuilt[dc$miRNA] == dc[[L]]) })
cat("control: deposited count columns rebuilt from the full table (non-retained rows summed into Unaligned):", sum(ok), "of", length(ok), "\n")
if (!all(ok)) stop("CONTROL FAILED")

g <- gzfile("data/miRNA_counts_all_sequences.tsv.gz", "w"); write.table(ct, g, sep = "\t", quote = FALSE, row.names = FALSE); close(g)
write.table(lib, "data/miRNA_libraries_all.tsv", sep = "\t", quote = FALSE, row.names = FALSE, na = "")

## predictions per library: the mature_seq and star_seq lines of each miRDP2 *_predictions file (the catalogue,
## data/Picea_mature.fa, holds both arms), matched exactly to the catalogue sequences
cat_ <- read.delim("data/predicted_miRNA_catalogue.tsv", stringsAsFactors = FALSE)
pf <- list.files(RES, pattern = "\\.fq\\.gz\\.dedup_predictions$", recursive = TRUE, full.names = TRUE)
pf <- pf[dirname(pf) == file.path(RES, sub("_predictions$", "", basename(pf)))]
cat("prediction files:", length(pf), "\n")
pl <- do.call(rbind, lapply(pf, function(f) { x <- readLines(f); k <- grepl("^(mature|star)_seq\\s", x)
  if (!any(k)) return(NULL)
  unique(data.frame(library = sub("\\.fq\\.gz\\.dedup_predictions$", "", basename(f)), arm = sub("_seq.*", "", x[k]),
                    sequence = sub("^(mature|star)_seq\\s+", "", x[k]))) }))
pl$sequence <- trimws(pl$sequence)
pl$sequence_id <- cat_$id[match(pl$sequence, cat_$sequence)]
cat("distinct predicted sequences (mature or star):", length(unique(pl$sequence)), "| matched to the catalogue:",
    length(unique(pl$sequence_id[!is.na(pl$sequence_id)])), "of", nrow(cat_), "| libraries with predictions:", length(unique(pl$library)), "\n")
if (length(unique(pl$sequence_id[!is.na(pl$sequence_id)])) != nrow(cat_)) stop("CONTROL FAILED: catalogue not covered by the prediction files")
pl <- unique(pl[!is.na(pl$sequence_id), c("sequence_id", "library", "arm")])
g <- gzfile("data/predicted_sequences_by_library.tsv.gz", "w"); write.table(pl, g, sep = "\t", quote = FALSE, row.names = FALSE); close(g)
