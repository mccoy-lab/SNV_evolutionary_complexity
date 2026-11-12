#!/usr/bin/env Rscript
# Alluvial plot of the filter ledger (rule filter_ledger)
# usage: Rscript plot_filter_alluvial.R <donor.filter_ledger.tsv> <out.pdf>

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggalluvial)
  library(cowplot)
  library(colorspace)
  library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
led <- fread(args[1], sep = "\t", colClasses = list(character = c("sample", "type", "reason")))
donor <- led$donor[1]

# colours (colorspace)
cvd_palette <- function(n) {
  h <- sequential_hcl(max(n, 2), palette = "Batlow")
  h[order(c(seq(1, length(h), 2), seq(2, length(h), 2)))][seq_len(n)]
}
greys <- sequential_hcl(7, palette = "Grays")          # dark to light; greys[4] = #969696
# text on a fill: dark on light fills, white on dark ones
ink <- function(fill) ifelse(coords(as(hex2RGB(fill), "polarLUV"))[, "L"] > 55, greys[1], "white")

# short numbers: 632, 1.2K, 12K, 1.2M, 25M
short_num <- function(x) vapply(x, function(v) {
  if (is.na(v)) return(NA_character_)
  u <- if (abs(v) >= 999.5e3) c(1e6, "M") else if (abs(v) >= 999.5) c(1e3, "K") else c(1, "")
  w <- v / as.numeric(u[1])
  d <- if (u[2] != "" && abs(w) < 9.95) 1 else 0
  sub("\\.0$", "", paste0(formatC(round(w, d), format = "f", digits = d, big.mark = ","))) |> paste0(u[2])
}, character(1))

## ---- page 1: alluvial plot of SNV alleles ----
al <- led[level == "allele" & type == "snp"]
steps <- unique(led[order(step_order), .(step_order, step)])
step_lab <- steps$step

rem <- al[status == "removed" & n > 0]
pass_n <- al[status == "retained" & step_order == max(step_order), n]
cohorts <- rbind(rem[, .(k = step_order, reason, n)], data.table(k = Inf, reason = "PASS", n = pass_n))[n > 0]
lodes <- rbindlist(lapply(seq_len(nrow(cohorts)), function(i) {
  c <- cohorts[i]
  data.table(cohort = paste(c$k, c$reason), x = steps$step_order, n = c$n,
             stratum = ifelse(steps$step_order < c$k, "retained", c$reason))
}))
lodes[, x := factor(step_lab[match(x, steps$step_order)], levels = step_lab)]
lodes[stratum == "PASS", stratum := "retained"]

# strata
reason_order <- unique(rem[order(step_order), reason])
lodes[, stratum := factor(stratum, levels = c(reason_order, "retained"))]

# counts in the strata
min_h <- 0.025 * sum(cohorts$n)
first_x <- setNames(match(step_lab[match(rem$step_order, steps$step_order)], step_lab), rem$reason)
show <- function(stratum, x) {
  s <- as.character(stratum)
  s == "retained" | (s %in% names(first_x) & first_x[s] == x)
}

pal <- c(retained = greys[4], setNames(cvd_palette(length(reason_order)), reason_order))
text_col <- setNames(ink(pal), names(pal))
leg_lab <- c(retained = "retained", setNames(paste0(rem$reason, " (", short_num(rem$n), ")"), rem$reason))

# plot
p1 <- ggplot(lodes, aes(x = x, stratum = stratum, alluvium = cohort, y = n, fill = stratum)) +
  geom_stratum(width = 1, linewidth = 0.4, colour = "white") +
  geom_text(stat = "stratum",
            aes(label = after_stat(ifelse(show(stratum, x) & count >= min_h, short_num(count), "")),
                colour = after_stat(text_col[as.character(stratum)])),
            size = 2.3, fontface = "bold") +
  scale_colour_identity() +
  scale_fill_manual(values = pal, breaks = c("retained", reason_order), labels = leg_lab, name = NULL) +
  scale_x_discrete(expand = c(0, 0)) +
  scale_y_continuous(labels = short_num, expand = expansion(mult = c(0, 0.02))) +
  labs(x = NULL, y = "SNV alleles", title = paste0(donor, ": SNV alleles through the filtering steps"),
       subtitle = paste("Each allele is attributed to the first step it fails")) +
  theme_cowplot(font_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), plot.subtitle = element_text(size = 9),
        legend.position = "right")

## ---- page 2: genotypes per clone ----
gt <- led[level == "genotype"]
p2 <- NULL
if (nrow(gt)) {
  gt[, class := fcase(reason == "called", "called",
                      reason == "no_call", "missing (no-call)",
                      default = "missing (CNA mask)")]
  gt[, where := ifelse(step == "cna_mask", "All sites, at the CNA mask", "Final PASS sites")]
  # clones removed by the clonality filter are marked
  gone <- led[level == "sample" & step == "clonality" & status == "removed", sample]
  gt[sample %in% gone, sample := paste0(sample, " *")]
  g <- gt[, .(n = sum(n)), by = .(sample, where, class)]
  g[, frac := n / sum(n), by = .(sample, where)]
  g[, class := factor(class, levels = c("missing (CNA mask)", "missing (no-call)", "called"))]
  p2 <- ggplot(g, aes(x = sample, y = frac, fill = class)) +
    geom_col(width = 1, linewidth = 0.4, colour = "white") +
    facet_wrap(~where, ncol = 1) +
    scale_fill_manual(values = c("called" = greys[6],
                                 setNames(cvd_palette(8)[c(1, 4)], c("missing (CNA mask)", "missing (no-call)"))), name = NULL) +
    scale_y_continuous(labels = label_percent()) +
    labs(x = NULL, y = "Genotypes", title = paste0(donor, ": genotypes per clone"),
         caption = if (length(gone)) "* removed by the clonality filter (not in the phylogenetic input)") +
    theme_cowplot(font_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), strip.background = element_blank(),
          strip.text = element_text(face = "bold", hjust = 0))
}

pdf(args[2], width = 12, height = 7)
print(p1)
if (!is.null(p2)) print(p2)
invisible(dev.off())
