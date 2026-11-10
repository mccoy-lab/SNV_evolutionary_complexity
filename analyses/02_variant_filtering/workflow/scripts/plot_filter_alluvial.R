#!/usr/bin/env Rscript
# Alluvial plot of the filter ledger (rule filter_ledger)
# usage: Rscript plot_filter_alluvial.R <donor.filter_ledger.tsv> <out.pdf>

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggalluvial)
  library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
led <- fread(args[1], sep = "\t", colClasses = list(character = c("sample", "type", "reason")))
donor <- led$donor[1]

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
# strata, top to bottom: removal reasons in step order, retained at the bottom. Each step's removals then sit right
# above retained (the strata of later steps are still empty), so no flow crosses an earlier removal
reason_order <- unique(al[status == "removed" & n > 0][order(step_order), reason])
lodes[, stratum := factor(stratum, levels = c(reason_order, "retained"))]

pal <- c(retained = "grey60",
         setNames(hcl.colors(max(length(reason_order), 1), "Dark 3")[seq_along(reason_order)], reason_order))

p1 <- ggplot(lodes, aes(x = x, stratum = stratum, alluvium = cohort, y = n, fill = stratum)) +
  geom_flow(stat = "alluvium", lode.guidance = "frontback", alpha = 0.5, width = 0.35) +
  geom_stratum(width = 0.35, linewidth = 0.15, colour = "white") +
  scale_fill_manual(values = pal, breaks = c("retained", reason_order), name = NULL) +
  scale_y_continuous(labels = label_comma()) +
  labs(x = NULL, y = "SNV alleles", title = paste0(donor, ": SNV alleles through the filtering steps"),
       subtitle = "Each allele is attributed to the first step it fails") +
  theme_minimal(base_size = 10) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major.x = element_blank(),
        legend.position = "right")

## ---- page 2: genotypes per clone ----
gt <- led[level == "genotype"]
p2 <- NULL
if (nrow(gt)) {
  gt[, class := fcase(reason == "called", "called",
                      reason == "no_call", "missing (no-call)",
                      default = "missing (CNA mask)")]
  gt[, where := ifelse(step == "cna_mask", "All sites, at the CNA mask", "Final PASS sites")]
  g <- gt[, .(n = sum(n)), by = .(sample, where, class)]
  g[, frac := n / sum(n), by = .(sample, where)]
  g[, class := factor(class, levels = c("missing (CNA mask)", "missing (no-call)", "called"))]
  p2 <- ggplot(g, aes(x = sample, y = frac, fill = class)) +
    geom_col(width = 0.8) +
    facet_wrap(~where, ncol = 1) +
    scale_fill_manual(values = c("called" = "grey75", "missing (no-call)" = "#E69F00",
                                 "missing (CNA mask)" = "#0072B2"), name = NULL) +
    scale_y_continuous(labels = label_percent()) +
    labs(x = NULL, y = "Genotypes", title = paste0(donor, ": genotypes per clone")) +
    theme_minimal(base_size = 10) +
    theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid.major.x = element_blank())
}

pdf(args[2], width = 12, height = 7)
print(p1)
if (!is.null(p2)) print(p2)
invisible(dev.off())
