#!/usr/bin/env Rscript
# PDF summary of both arms: a cover page with one row per donor, then one page per donor with a cophylo plot of the
# CellPhy ML tree against the MPBoot tree (GT10 branch lengths) and that donor's statistics.
#
# USAGE: summary_report.R <out.pdf> <settings> <donor> <ml.pruned.nwk> <mp.pruned.nwk> <tree_comparison.tsv>
#                         <sample_counts.tsv> [<donor> <ml> <mp> <tsv> <counts> ...]
#   settings: one line of run settings for the page footers
#   trees:    rooted, outgroup dropped, support as node labels (root_and_prune.R)

suppressPackageStartupMessages({
    library(ape)
    library(phangorn)
    library(phytools)
})

# UTF-8 text (delta, minus, >=, check mark): batch jobs often run in the C locale
for (loc in c("C.UTF-8", "en_US.UTF-8", "C.utf8")) if (nzchar(suppressWarnings(Sys.setlocale("LC_CTYPE", loc)))) break

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 7 || (length(args) - 2) %% 5 != 0) {
    stop("usage: summary_report.R <out.pdf> <settings> (<donor> <ml.nwk> <mp.nwk> <comparison.tsv> <counts.tsv>)...")
}
out_pdf <- args[1]
settings <- args[2]
groups <- split(args[-(1:2)], rep(seq_len((length(args) - 2) / 5), each = 5))

SUPPORT_MIN <- 70          # "well supported" node threshold
LABEL_MAX_TIPS <- 80       # above this, tip labels are hidden
DISCORDANT_COL <- "#D85A30"
CONCORDANT_COL <- "#888780"
MUTED_COL <- "grey40"

## -- data -- ##

support_values <- function(tree) {
    v <- suppressWarnings(as.numeric(tree$node.label))
    v[!is.na(v)]
}

# Tip set of the clade just above each tip (its sister group plus itself), as one string per tip
parent_clades <- function(tree) {
    parents <- tree$edge[match(seq_len(Ntip(tree)), tree$edge[, 2]), 1]
    clades <- vapply(parents, function(p) paste(sort(tree$tip.label[Descendants(tree, p, "tips")[[1]]]), collapse = ","),
                     character(1))
    setNames(clades, tree$tip.label)
}

# Clade (sorted tip set) below each edge
edge_clades <- function(tree) {
    vapply(tree$edge[, 2], function(node) paste(sort(tree$tip.label[Descendants(tree, node, "tips")[[1]]]), collapse = ","),
           character(1))
}

load_donor <- function(g) {
    d <- list(donor = g[1], ml = read.tree(g[2]), mp = read.tree(g[3]))
    d$stats <- read.delim(g[4], stringsAsFactors = FALSE)
    counts <- read.delim(g[5], stringsAsFactors = FALSE)
    counts <- counts[counts$sample %in% d$ml$tip.label, ]          # clones only, not the outgroup
    d$calls <- colSums(counts[, c("present", "absent", "ambiguous")])
    if (!setequal(d$ml$tip.label, d$mp$tip.label)) stop(sprintf("%s: the ML and MP trees have different tips", d$donor))
    d$support <- list(ml = support_values(d$ml), mp = support_values(d$mp))
    # A clone is discordant when its sister group differs between the two rooted trees
    ml_cl <- parent_clades(d$ml)
    mp_cl <- parent_clades(d$mp)[names(ml_cl)]
    d$discordant <- setNames(ml_cl != mp_cl, names(ml_cl))
    d
}

donors <- lapply(groups, load_donor)

## -- formatting -- ##

fmt_num <- function(x, digits = 1) {
    if (is.null(x) || length(x) == 0 || is.na(x)) return("NA")
    formatC(x, format = "f", digits = digits, big.mark = ",")
}
fmt_int <- function(x) fmt_num(x, 0)
fmt_p <- function(p, reps = NULL) {
    if (is.null(p) || is.na(p)) return("NA")
    if (!is.null(reps) && p == 0) return(paste0("< ", format(1 / reps, scientific = FALSE)))
    if (p < 1e-4) return(formatC(p, format = "e", digits = 1))
    formatC(p, format = "g", digits = 2)
}
fmt_pct <- function(x) if (is.na(x)) "NA" else sprintf("%.0f%%", 100 * x)
# Tree with the higher lnL, flagged when the SH test does not separate the two trees
higher_lnl <- function(s) {
    tree <- toupper(s$test_better)
    if (tree == "TIE" || is.na(s$sh_p) || s$sh_p < 0.05) tree else paste(tree, "(n.s.)")
}
med <- function(v) if (length(v)) median(v) else NA_real_
share_ge <- function(v, t) if (length(v)) mean(v >= t) else NA_real_
minus <- function(s) gsub("-", "−", s)

footer <- function(page, n_pages) {
    mtext(settings, side = 1, outer = TRUE, adj = 0, line = 0.6, cex = 0.6, col = MUTED_COL)
    mtext(sprintf("page %d of %d", page, n_pages), side = 1, outer = TRUE, adj = 1, line = 0.6, cex = 0.6, col = MUTED_COL)
}

## -- cover page -- ##

COVER_ROWS <- 24
cover_pages <- split(donors, ceiling(seq_along(donors) / COVER_ROWS))
n_pages <- length(cover_pages) + length(donors)

draw_cover <- function(chunk, page) {
    par(mar = c(0, 0, 0, 0), oma = c(2, 2.5, 2.5, 2.5))
    plot.new()
    plot.window(c(0, 1), c(0, 1))
    text(0, 0.98, sprintf("Phylogenetic inference summary: %d donors", length(donors)), adj = c(0, 1), cex = 1.5, font = 2)
    text(0, 0.925, paste("CellPhy ML tree (arm 1) vs MPBoot topology with GT10 branch lengths (arm 2).",
                         "Tests use per-site log-likelihoods; p values are for ML and MP fitting equally well."),
         adj = c(0, 1), cex = 0.75, col = MUTED_COL)

    cols <- c("Donor", "Clones", "VCF sites", "RF (norm)", "Discordant", "ΔlnL", "KH p (RELL)", "SH p", "Higher lnL",
              "Median support ML / MP")
    x <- c(0, 0.11, 0.2, 0.31, 0.42, 0.53, 0.63, 0.74, 0.83, 1)
    adj_x <- c(0, rep(1, 8), 1)
    y0 <- 0.85
    dy <- 0.033
    for (j in seq_along(cols)) text(x[j], y0, cols[j], adj = c(adj_x[j], 0.5), cex = 0.75, col = MUTED_COL)
    segments(0, y0 - dy / 2, 1, y0 - dy / 2, col = "grey80")
    for (i in seq_along(chunk)) {
        d <- chunk[[i]]
        s <- d$stats
        sig <- !is.na(s$sh_p) && s$sh_p < 0.05
        vals <- c(d$donor, fmt_int(s$n_tips), fmt_int(s$test_n_sites),
                  sprintf("%d (%.2f)", as.integer(s$rf), s$rf_norm),
                  sprintf("%d / %d", sum(d$discordant), length(d$discordant)),
                  minus(fmt_num(s$test_delta_lnl)), fmt_p(s$kh_p_rell, s$rell_reps), fmt_p(s$sh_p, s$rell_reps),
                  higher_lnl(s),
                  sprintf("%s / %s", fmt_int(med(d$support$ml)), fmt_int(med(d$support$mp))))
        y <- y0 - i * dy
        for (j in seq_along(vals)) {
            text(x[j], y, vals[j], adj = c(adj_x[j], 0.5), cex = 0.8, font = if (sig && j %in% 7:9) 2 else 1)
        }
    }
    text(0, y0 - (length(chunk) + 1.2) * dy,
         paste0("Bold: SH p < 0.05; n.s.: SH p ≥ 0.05. Higher lnL: the tree that fits better, whether or not significantly.\nDiscordant: clones whose sister group differs between the two rooted trees. ",
                "ΔlnL = lnL(ML) − lnL(MP), from RAxML-NG site log-likelihoods."),
         adj = c(0, 1), cex = 0.65, col = MUTED_COL)
    footer(page, n_pages)
}

## -- donor page -- ##

# Rows of the statistics panel: section headers (one string), or label + ML + MP values (NA for a single value)
stats_rows <- function(d) {
    s <- d$stats
    fitch_mp <- sprintf("%s %s", fmt_int(s$mp_parsimony), if (s$mp_parsimony == s$mpboot_score) "✓" else
        sprintf("(MPBoot %s)", fmt_int(s$mpboot_score)))
    calls <- d$calls / sum(d$calls)
    list(
        "Likelihood (CellPhy GT10+FO)",
        c("", "ML", "MP"),
        c("lnL", minus(fmt_num(s$ml_lnl)), minus(fmt_num(s$mp_lnl))),
        c("Tree length", fmt_num(s$ml_tree_length, 3), fmt_num(s$mp_tree_length, 3)),
        c("ΔlnL", minus(fmt_num(s$delta_lnl)), NA),
        "Tree tests (RAxML-NG site lnL)",
        c("ΔlnL / 2ΔlnL", sprintf("%s / %s", minus(fmt_num(s$test_delta_lnl)), minus(fmt_num(s$test_lr))), NA),
        c("KH z", minus(fmt_num(s$kh_z, 2)), NA),
        c("KH p normal / RELL", sprintf("%s / %s", fmt_p(s$kh_p_normal), fmt_p(s$kh_p_rell, s$rell_reps)), NA),
        c("SH p", fmt_p(s$sh_p, s$rell_reps), NA),
        c("RELL replicates", fmt_int(s$rell_reps), NA),
        "Topology and support",
        c("", "ML", "MP"),
        c("RF (normalized)", sprintf("%d (%.2f)", as.integer(s$rf), s$rf_norm), NA),
        c("Discordant clones", sprintf("%d of %d", sum(d$discordant), length(d$discordant)), NA),
        c("Fitch score", fmt_int(s$ml_parsimony), fitch_mp),
        c("Median support", fmt_int(med(d$support$ml)), fmt_int(med(d$support$mp))),
        c(sprintf("Nodes ≥ %d", SUPPORT_MIN), fmt_pct(share_ge(d$support$ml, SUPPORT_MIN)),
          fmt_pct(share_ge(d$support$mp, SUPPORT_MIN))),
        "Binary alignment (VAF calls, clones)",
        c("Present / absent / ?", sprintf("%s / %s / %s", fmt_pct(calls[["present"]]), fmt_pct(calls[["absent"]]),
                                          fmt_pct(calls[["ambiguous"]])), NA),
        c("Characters", fmt_int(s$n_sites), NA)
    )
}

draw_stats <- function(d) {
    par(mar = c(0, 1, 0, 0))
    plot.new()
    plot.window(c(0, 1), c(0, 1))
    s <- d$stats
    sig <- !is.na(s$sh_p) && s$sh_p < 0.05
    # Headline: the tree with the higher lnL, and whether the difference is significant
    rect(0, 0.9, 0.48, 1, col = "grey95", border = NA)
    rect(0.52, 0.9, 1, 1, col = "grey95", border = NA)
    text(0.03, 0.975, "Higher lnL", adj = c(0, 1), cex = 0.75, col = MUTED_COL)
    text(0.03, 0.935, toupper(s$test_better), adj = c(0, 0.5), cex = 1.3, font = 2)
    if (s$test_better != "tie") {
        text(0.03 + strwidth(toupper(s$test_better), cex = 1.3, font = 2) + 0.02, 0.933,
             if (sig) "(significant)" else "(not significant)", adj = c(0, 0.5), cex = 0.75,
             col = if (sig) DISCORDANT_COL else MUTED_COL)
    }
    text(0.55, 0.975, "SH p", adj = c(0, 1), cex = 0.75, col = MUTED_COL)
    text(0.55, 0.935, fmt_p(s$sh_p, s$rell_reps), adj = c(0, 0.5), cex = 1.3, font = 2,
         col = if (sig) DISCORDANT_COL else "black")

    y <- 0.86
    dy <- 0.034
    for (r in stats_rows(d)) {
        if (length(r) == 1) {
            y <- y - 0.012
            text(0, y, r, adj = c(0, 0.5), cex = 0.8, font = 2)
            segments(0, y - dy / 2, 1, y - dy / 2, col = "grey80")
        } else {
            text(0, y, r[1], adj = c(0, 0.5), cex = 0.75, col = MUTED_COL)
            header <- r[1] == ""
            if (is.na(r[3])) {
                text(1, y, r[2], adj = c(1, 0.5), cex = 0.78)
            } else {
                text(0.72, y, r[2], adj = c(1, 0.5), cex = if (header) 0.72 else 0.78, col = if (header) MUTED_COL else "black")
                text(1, y, r[3], adj = c(1, 0.5), cex = if (header) 0.72 else 0.78, col = if (header) MUTED_COL else "black")
            }
        }
        y <- y - dy
    }
}

# Round, readable scale-bar length for a tree (about a fifth of its root-to-tip height)
scale_length <- function(tree) {
    h <- max(node.depth.edgelength(tree))
    if (!is.finite(h) || h <= 0) return(0)
    target <- h / 5
    10^floor(log10(target)) * c(1, 2, 5)[findInterval(target / 10^floor(log10(target)), c(1, 2, 5))]
}

draw_cophylo <- function(d) {
    n <- Ntip(d$ml)
    show_tips <- n <= LABEL_MAX_TIPS
    fsize <- if (show_tips) min(0.8, 24 / n) else 0.5
    node_cex <- max(0.35, min(0.6, 20 / n))
    obj <- cophylo(d$ml, d$mp, rotate = TRUE, print = FALSE)

    disc <- d$discordant[obj$assoc[, 1]]
    bars <- c(scale_length(obj$trees[[1]]), scale_length(obj$trees[[2]]))
    # Edges whose clade is not a clade of the other (rooted) tree
    clades <- lapply(obj$trees, edge_clades)
    edge_col <- list(left = ifelse(clades[[1]] %in% clades[[2]], "black", DISCORDANT_COL),
                     right = ifelse(clades[[2]] %in% clades[[1]], "black", DISCORDANT_COL))
    plot(obj, edge.col = edge_col, link.type = "straight", link.lwd = ifelse(disc, 1.3, 0.8), link.lty = ifelse(disc, "solid", "dashed"),
         link.col = ifelse(disc, DISCORDANT_COL, CONCORDANT_COL), fsize = fsize,
         ftype = if (show_tips) "reg" else "off", part = 0.42, lwd = 1.2, pts = FALSE,
         scale.bar = bars, ylim = c(-0.1, 1.04))  # default top of 1 clips the top tip's label and support value
    # Scale-bar lengths: plot.cophylo draws the bars from x = -0.5 and to x = 0.5 at y = -0.05; each tree is scaled to
    # its own half of the plot
    text(-0.5, -0.07, sprintf("%g subs/site", bars[1]), adj = c(0, 1), cex = 0.65, col = MUTED_COL, xpd = NA)
    text(0.5, -0.07, sprintf("%g subs/site", bars[2]), adj = c(1, 1), cex = 0.65, col = MUTED_COL, xpd = NA)

    # Support (node labels travel with their nodes through cophylo's rotations)
    for (side in 1:2) {
        tr <- obj$trees[[side]]
        lab <- tr$node.label
        keep <- !is.na(lab) & lab != ""
        if (!any(keep)) next
        nodelabels.cophylo(text = lab[keep], node = Ntip(tr) + which(keep), which = c("left", "right")[side],
                           frame = "none", cex = node_cex, adj = if (side == 1) c(1.15, -0.35) else c(-0.15, -0.35))
    }
    mtext("CellPhy ML · FBP support", side = 3, adj = 0.02, line = 0.2, cex = 0.75, col = MUTED_COL)
    mtext("MPBoot MP · UFBoot support", side = 3, adj = 0.98, line = 0.2, cex = 0.75, col = MUTED_COL)
    legend("bottom", horiz = TRUE, bty = "n", cex = 0.7, inset = c(0, -0.02), xpd = NA,
           lty = c("dashed", "solid", "solid"), lwd = c(0.8, 1.3, 2.5), col = c(CONCORDANT_COL, DISCORDANT_COL, DISCORDANT_COL),
           legend = c("clone: same sister group", "clone: different sister group", "branch: clade not in the other tree"))
}

draw_donor <- function(d, page) {
    s <- d$stats
    layout(matrix(1:2, 1), widths = c(1.65, 1))
    par(oma = c(2, 1.5, 3, 1.5))
    par(mar = c(3, 0, 1.4, 0))
    draw_cophylo(d)
    draw_stats(d)
    mtext(d$donor, side = 3, outer = TRUE, adj = 0, line = 1.1, cex = 1.4, font = 2)
    mtext(sprintf("%s clones · %s VCF sites · rooted on the outgroup, which is then dropped",
                  fmt_int(s$n_tips), fmt_int(s$test_n_sites)),
          side = 3, outer = TRUE, adj = 1, line = 1.1, cex = 0.75, col = MUTED_COL)
    footer(page, n_pages)
}

## -- write -- ##

# cairo_pdf draws the Unicode symbols (delta, minus, >=, check mark); without cairo, fall back to pdf() and ASCII
# (capabilities() can report cairo while its library fails to load, so check that the device actually opened)
cairo_ok <- capabilities("cairo") &&
    !inherits(suppressWarnings(try(cairo_pdf(out_pdf, width = 11, height = 8.5, onefile = TRUE), silent = TRUE)), "try-error") &&
    names(dev.cur()) != "null device"
if (!cairo_ok) {
    message("cairo is not available: writing with pdf() and ASCII symbols")
    pdf(out_pdf, width = 11, height = 8.5, onefile = TRUE, useDingbats = FALSE)
    ascii <- c("\u0394" = "d", "\u2212" = "-", "\u2265" = ">=", "\u2713" = "ok", "\u00b7" = "-")
    text <- function(x, y = NULL, labels = seq_along(x), ...) {
        for (k in names(ascii)) labels <- gsub(k, ascii[[k]], labels, fixed = TRUE)
        graphics::text(x, y, labels, ...)
    }
    mtext <- function(text, ...) {
        for (k in names(ascii)) text <- gsub(k, ascii[[k]], text, fixed = TRUE)
        graphics::mtext(text, ...)
    }
}
page <- 0
for (chunk in cover_pages) {
    page <- page + 1
    draw_cover(chunk, page)
}
for (d in donors) {
    page <- page + 1
    draw_donor(d, page)
}
invisible(dev.off())
message(sprintf("wrote %s: %d pages, %d donors", out_pdf, n_pages, length(donors)))
