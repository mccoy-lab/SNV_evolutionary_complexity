#!/usr/bin/env Rscript
# Compare the CellPhy ML tree with the MPBoot topology (GT10 branch lengths) for one donor.
#
# USAGE: compare_trees.R <donor> <alignment.phy> <ml.bestTree> <ml.log> <mp.bestTree> <mp.log> <mpboot.log>
#                        <ml.siteLH> <mp.siteLH> <rell_reps> <seed> <out.tsv>

suppressPackageStartupMessages({
    library(ape)
    library(phangorn)
})

args <- commandArgs(trailingOnly = TRUE)
arg_names <- c("donor", "aln", "ml_tree", "ml_log", "mp_tree", "mp_log", "mpboot_log",
               "ml_sitelh", "mp_sitelh", "reps", "seed", "out")
if (length(args) != length(arg_names)) stop(paste("usage: compare_trees.R", paste0("<", arg_names, ">", collapse = " ")))
names(args) <- arg_names

# Last match of a numeric field in a log file
log_value <- function(path, pattern) {
    lines <- readLines(path, warn = FALSE)
    hits <- Filter(length, regmatches(lines, regexec(pattern, lines)))
    if (!length(hits)) stop(sprintf("no line matching '%s' in %s", pattern, path))
    as.numeric(tail(hits, 1)[[1]][2])
}

# RAxML-NG .siteLH: line 1 "<n_trees> <n_sites>", then "<tree> <lnl_1> ... <lnl_n>" per tree
read_sitelh <- function(path) {
    lines <- readLines(path, warn = FALSE)
    n <- as.integer(strsplit(trimws(lines[1]), "\\s+")[[1]][2])
    v <- as.numeric(strsplit(trimws(lines[2]), "\\s+")[[1]][-1])
    if (length(v) != n || anyNA(v)) stop(sprintf("%s: expected %d site log-likelihoods", path, n))
    v
}

aln <- read.phyDat(args[["aln"]], format = "phylip", type = "DNA")
trees <- list(ml = read.tree(args[["ml_tree"]]), mp = read.tree(args[["mp_tree"]]))
for (m in names(trees)) {
    if (!setequal(trees[[m]]$tip.label, names(aln))) stop(sprintf("%s tree tips differ from the alignment", m))
}

lnl_pattern <- "Final LogLikelihood: (-?[0-9.]+)"
mpboot_score <- log_value(args[["mpboot_log"]], "BEST SCORE FOUND : ([0-9]+)")

row <- data.frame(
    donor = args[["donor"]],
    n_tips = Ntip(trees$ml),
    n_sites = sum(attr(aln, "weight")),
    ml_lnl = log_value(args[["ml_log"]], lnl_pattern),
    mp_lnl = log_value(args[["mp_log"]], lnl_pattern),
    ml_tree_length = sum(trees$ml$edge.length),
    mp_tree_length = sum(trees$mp$edge.length),
    ml_parsimony = parsimony(trees$ml, aln, method = "fitch"),
    mp_parsimony = parsimony(trees$mp, aln, method = "fitch"),
    mpboot_score = mpboot_score,
    rf = RF.dist(trees$ml, trees$mp, rooted = FALSE),
    rf_norm = RF.dist(trees$ml, trees$mp, normalize = TRUE, rooted = FALSE)
)
row$delta_lnl <- row$ml_lnl - row$mp_lnl

# MPBoot's reported score should match phangorn's Fitch score on its topology
if (row$mp_parsimony != row$mpboot_score) {
    warning(sprintf("MPBoot score %d != Fitch score %d of the MP topology", row$mpboot_score, row$mp_parsimony))
}

## -- KH and SH tests -- ##
l_ml <- read_sitelh(args[["ml_sitelh"]])
l_mp <- read_sitelh(args[["mp_sitelh"]])
if (length(l_ml) != length(l_mp)) stop("the two siteLH files have different numbers of sites")
d <- l_ml - l_mp
n <- length(d)
delta <- sum(d)
reps <- as.integer(args[["reps"]])

set.seed(as.integer(args[["seed"]]))
delta_star <- vapply(seq_len(reps), function(i) sum(d[sample.int(n, n, replace = TRUE)]), numeric(1))
centered <- delta_star - delta

z <- if (var(d) > 0) delta / sqrt(n * var(d)) else NA_real_
row$test_n_sites <- n
row$test_ml_lnl <- sum(l_ml)
row$test_mp_lnl <- sum(l_mp)
row$test_delta_lnl <- delta
row$test_lr <- 2 * delta
row$test_better <- if (delta > 0) "ml" else if (delta < 0) "mp" else "tie"
row$kh_z <- z
row$kh_p_normal <- if (is.na(z)) NA_real_ else 2 * pnorm(-abs(z))
row$kh_p_rell <- mean(abs(centered) >= abs(delta))
row$sh_p <- if (delta == 0) 1 else mean(sign(delta) * centered >= abs(delta))
row$rell_reps <- reps

write.table(row, args[["out"]], sep = "\t", quote = FALSE, row.names = FALSE)
