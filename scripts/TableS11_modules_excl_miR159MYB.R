## Shuffled-target comparison (as in scripts/TableS11_chance_comparisons.R) for the conserved transcription-factor
## modules without the miR159-MYB pairs. Uses the definitions, statistics and shuffling of TableS11_chance_comparisons.R
## by running its code up to the first random draw, so the pair sets and counts are the same as in Supplementary Table S11.
## Set A: module pairs minus every pair in the miR159 module (the pair is dropped even if it also belongs to another module).
## Set B: pairs in any module other than miR159 (the TableS11 "TF modules excl. miR159" set).
## Control: the full module set with the seed used in TableS11 must reproduce the deposited row.
## Output: results/target_support_modules_excl_miR159.tsv
Sys.setenv(OUT_PREFIX = file.path(tempdir(), "tableS11_"))     # keeps TableS11's own by-family output out of results/
src <- readLines("scripts/TableS11_chance_comparisons.R")
stop_at <- grep("^set\\.seed\\(7\\)", src); stopifnot(length(stop_at) == 1)
eval(parse(text = src[1:(stop_at - 1)]))

B <- 2000
setA <- inmod(tfmods) & !inmod("miR159"); setB <- inmod(setdiff(tfmods, "miR159"))
cat("module pairs", sum(inmod(tfmods)), "| miR159 module pairs", sum(inmod("miR159")), "| set A", sum(setA), "| set B", sum(setB),
    "| A and B identical:", identical(setA, setB), "\n")
o_all <- stat2(tp[inmod(tfmods), c("miRNA", "target")]); o_159 <- stat2(tp[inmod("miR159"), c("miRNA", "target")])
cat("opposite pairs: all modules", o_all["opp"], "of", o_all["opp"] + o_all["same"], "| miR159 module", o_159["opp"], "of", o_159["opp"] + o_159["same"], "\n")

set.seed(11); ctrl <- runsub(inmod(tfmods), "conserved transcription-factor modules", B)
dep <- read.delim("results/target_support_chance_shuffled_targets.tsv", stringsAsFactors = FALSE)
dep <- dep[dep$subset == "conserved transcription-factor modules", ]
same <- all.equal(dep[, c("stat", "observed", "null_median", "null_lo", "null_hi", "p_upper")],
                  ctrl[, c("stat", "observed", "null_median", "null_lo", "null_hi", "p_upper")], check.attributes = FALSE)
cat("control (full module set, seed 11, B = 2000) reproduces the deposited row:", isTRUE(same), "\n")
if (!isTRUE(same)) { print(same); stop("CONTROL FAILED") }

set.seed(11); rA <- runsub(setA, "modules without the miR159-MYB pairs (set A)", B)
out <- rbind(ctrl, rA)
if (!identical(setA, setB)) { set.seed(11); out <- rbind(out, runsub(setB, "pairs of modules other than miR159 (set B)", B)) }
out$iterations <- B
write.table(out, "results/target_support_modules_excl_miR159.tsv", sep = "\t", quote = FALSE, row.names = FALSE)
print(out[out$stat %in% c("opp", "same", "opp_frac"), ], row.names = FALSE)
