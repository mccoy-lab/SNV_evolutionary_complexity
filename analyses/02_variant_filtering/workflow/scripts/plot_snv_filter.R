#!/usr/bin/env Rscript
# Effect of each SNV filter (rule snv_filter_plot)
#
# One panel per filter: the distribution of the statistic the filter thresholds, stacked by each site's fate
#   - removed by this filter (it may also fail others)
#   - retained by this filter but removed by another
#   - PASS (no filter)
# with the threshold (dashed), plus an overview panel of the sites each filter flags (in total and uniquely).
# Sites a filter does not test (NA statistic) are left out of its panel and counted in its subtitle.
#
# Usage: Rscript plot_snv_filter.R <snv_filter_sites.tsv.gz> <settings.json> <out.pdf>

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(cowplot)
  library(colorspace)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
parse_flat_json <- function(txt) {
  # flat JSON object of numbers -> named list
  txt <- gsub("[{}\" ]", "", txt)
  kv <- strsplit(strsplit(txt, ",")[[1]], ":")
  setNames(lapply(kv, function(x) as.numeric(x[2])), vapply(kv, `[`, "", 1))
}
P <- parse_flat_json(args[2])

cols <- c("filter", "hemizygous", "n_clones", "n_missing", "n_informative", "mean_depth", "pgp_germline_prob",
          "rhobeta", "n_alt_clones", "n_carriers", "low_vaf_p", "median_gq", "median_gq_carriers", "pon",
          "germline_q", "noncarrier_q")
d <- fread(cmd = paste("gzip -dc", shQuote(args[1])), sep = "\t", select = cols, na.strings = "NA",
           colClasses = list(character = "filter"))
donor <- sub("\\.snv_filter_sites\\.tsv\\.gz$", "", basename(args[1]))
n <- nrow(d)

FILTERS <- c("depth", "germline", "pgp_germline", "bb_artifact", "uninformative", "low_vaf", "alt_in_noncarriers",
             "missing", "min_informative", "low_gq", "pon")
tagged <- paste0(";", d$filter, ";")
flag <- sapply(FILTERS, function(f) grepl(paste0(";", f, ";"), tagged, fixed = TRUE))
if (n == 0) flag <- matrix(FALSE, 0, length(FILTERS), dimnames = list(NULL, FILTERS))
is_pass <- d$filter == "PASS"
n_flags <- rowSums(flag)

# colours and labels (as in plot_filter_alluvial.R)
greys <- sequential_hcl(7, palette = "Grays")
fates <- c("removed by this filter", "removed by another filter", "PASS")
fate_col <- setNames(c("#D99C4C", greys[5], "#201158"), fates)
short_num <- function(x) vapply(x, function(v) {
  if (is.na(v)) return(NA_character_)
  u <- if (abs(v) >= 999.5e3) c(1e6, "M") else if (abs(v) >= 999.5) c(1e3, "K") else c(1, "")
  w <- v / as.numeric(u[1])
  dg <- if (u[2] != "" && abs(w) < 9.95) 1 else 0
  sub("\\.0$", "", paste0(formatC(round(w, dg), format = "f", digits = dg, big.mark = ","))) |> paste0(u[2])
}, character(1))
pct <- function(k, of) if (of == 0) "0%" else sprintf("%.1f%%", 100 * k / of)
neglog10 <- function(p, cap) pmin(-log10(pmax(p, 10^-cap)), cap)

fate <- function(f) factor(ifelse(flag[, f], fates[1], ifelse(is_pass, fates[3], fates[2])), levels = fates)
base_theme <- theme_cowplot(font_size = 8) +
  theme(plot.title = element_text(size = 9, face = "bold"), plot.subtitle = element_text(size = 7, colour = greys[2]),
        legend.position = "none", plot.margin = margin(6, 8, 6, 6))

# one panel: x = the filter's statistic (NA = not tested), threshold lines at thr
panel <- function(f, x, xlab, rule, thr = NULL, binwidth = NULL, bins = 40, boundary = NULL, center = NULL,
                  transform = "identity", note = NULL) {
  dd <- data.table(x = x, fate = fate(f))
  untested <- sum(is.na(dd$x))
  dd <- dd[!is.na(x)]
  k <- sum(flag[, f])
  sub <- paste(c(rule, if (untested > 0) paste0(short_num(untested), " sites not tested, not shown"), note),
               collapse = "\n")
  g <- ggplot(dd, aes(x, fill = fate)) +
    geom_histogram(binwidth = binwidth, bins = bins, boundary = boundary, center = center, colour = NA,
                   position = position_stack(reverse = TRUE)) +
    scale_fill_manual(values = fate_col, drop = FALSE) +
    scale_x_continuous(transform = transform, labels = function(b) format(b, scientific = transform != "identity" &&
                                                                              min(b, na.rm = TRUE) < 0.01, trim = TRUE,
                                                                            drop0trailing = TRUE)) +
    scale_y_continuous(labels = short_num, expand = expansion(mult = c(0, 0.05))) +
    labs(x = xlab, y = "Sites", title = sprintf("%s: %s removed (%s)", f, short_num(k), pct(k, n)), subtitle = sub) +
    base_theme
  if (length(thr)) g <- g + geom_vline(xintercept = thr, linetype = "dashed", linewidth = 0.35, colour = greys[1])
  g
}

# one panel for a categorical statistic
bar_panel <- function(f, x, xlab, rule) {
  dd <- data.table(x = x, fate = fate(f))
  k <- sum(flag[, f])
  ggplot(dd, aes(x, fill = fate)) +
    geom_bar(width = 0.8, position = position_stack(reverse = TRUE)) +
    scale_fill_manual(values = fate_col, drop = FALSE) +
    scale_y_continuous(labels = short_num, expand = expansion(mult = c(0, 0.05))) +
    labs(x = xlab, y = "Sites", title = sprintf("%s: %s removed (%s)", f, short_num(k), pct(k, n)), subtitle = rule) +
    base_theme
}

hemi <- d$hemizygous == 1
n_hemi <- sum(hemi)
hemi_note <- if (n_hemi > 0) paste0(short_num(n_hemi), " hemizygous sites: depth x2") else NULL

panels <- list()

# depth: hemizygous sites have their bounds halved, so their depth is doubled here to share one threshold
depth_x <- pmax(d$mean_depth * ifelse(hemi, 2, 1), 0.5)
panels$depth <- panel("depth", depth_x, "Mean depth over clones (log scale)",
                      sprintf("removed: mean depth <= %g or >= %g", P$min_depth, P$max_depth),
                      thr = c(P$min_depth, P$max_depth), transform = "log10", note = hemi_note)

cap_g <- 50
panels$germline <- panel("germline", neglog10(d$germline_q, cap_g),
                         sprintf("-log10 q, pooled VAF below germline (capped at %d)", cap_g),
                         sprintf("removed: q >= 1e%g (not clearly below germline VAF)", P$germline_log10q),
                         thr = -P$germline_log10q, boundary = 0)

panels$pgp_germline <- panel("pgp_germline", d$pgp_germline_prob, "pGermlinePoly germline probability",
                             sprintf("removed: probability > %g", P$pgp_germline), thr = P$pgp_germline,
                             binwidth = 0.025, boundary = 0)

rho <- ifelse(d$n_alt_clones >= 2, pmax(d$rhobeta, 1e-6), NA)
panels$bb_artifact <- panel("bb_artifact", rho, "Beta-binomial overdispersion rho (log scale, floor 1e-6)",
                            sprintf("removed: rho <= %g, sites with >= 2 clones with alt reads", P$max_rho),
                            thr = P$max_rho, transform = "log10")

frac_cat <- function(k, of) {
  lev <- c("0", sprintf("%.1f-%.1f", seq(0, 0.9, 0.1), seq(0.1, 1, 0.1)), "all")
  r <- k / of
  out <- ifelse(of == 0, NA, ifelse(k == 0, "0", ifelse(k == of, "all",
                lev[2:11][pmin(floor(r * 10), 9) + 1])))
  factor(out, levels = lev)
}
panels$uninformative <- bar_panel("uninformative", frac_cat(d$n_carriers, d$n_informative),
                                  "Carriers / informative clones",
                                  "removed: no carrier clone or every informative clone a carrier") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

cap_v <- 20
panels$low_vaf <- panel("low_vaf", neglog10(d$low_vaf_p, cap_v),
                        sprintf("-log10 p, carrier VAF below clonal (capped at %d)", cap_v),
                        sprintf("removed: p <= %g", P$low_vaf_p), thr = -log10(P$low_vaf_p), boundary = 0)

cap_n <- 20
panels$alt_in_noncarriers <- panel("alt_in_noncarriers", neglog10(d$noncarrier_q, cap_n),
                                   sprintf("-log10 q, excess alt reads in non-carriers (capped at %d)", cap_n),
                                   sprintf("removed: q < %g", P$noncarrier_q), thr = -log10(P$noncarrier_q),
                                   boundary = 0)

miss <- d$n_missing / pmax(d$n_clones, 1)
panels$missing <- panel("missing", miss, "Fraction of clones missing (incl. CNA-masked)",
                        sprintf("removed: fraction >= %g", P$max_missing), thr = P$max_missing,
                        binwidth = 0.025, boundary = 0)

panels$min_informative <- panel("min_informative", d$n_informative, "Informative clones",
                                sprintf("removed: fewer than %g", P$min_informative), thr = P$min_informative - 0.5,
                                binwidth = max(1, ceiling(max(d$n_informative, 1, na.rm = TRUE) / 60)),
                                center = 0)

gq <- pmin(d$median_gq, d$median_gq_carriers, na.rm = TRUE)
panels$low_gq <- panel("low_gq", gq, "Lower of median GQ (all clones, carriers)",
                       sprintf("removed: either median < %g", P$min_gq), thr = P$min_gq, binwidth = 3, boundary = 0)

panels$pon <- bar_panel("pon", factor(ifelse(d$pon == 1, "in PON", "not in PON"), levels = c("not in PON", "in PON")),
                        NULL, "removed: site in the panel of normals")

# overview: sites flagged by each filter, split into flagged by that filter alone and by others too
ov <- rbindlist(lapply(FILTERS, function(f) data.table(
  filter = f, what = c("this filter only", "this and other filters"),
  k = c(sum(flag[, f] & n_flags == 1), sum(flag[, f] & n_flags > 1)))))
ov[, filter := factor(filter, levels = rev(FILTERS))]
ov[, what := factor(what, levels = c("this and other filters", "this filter only"))]
tot <- ov[, .(k = sum(k)), by = filter]
n_pass <- sum(is_pass)
overview <- ggplot(ov, aes(k, filter, fill = what)) +
  geom_col(width = 0.75) +
  geom_text(data = tot, aes(k, filter, label = short_num(k)), inherit.aes = FALSE, hjust = -0.15, size = 2.3,
            colour = greys[1]) +
  scale_fill_manual(values = c("this filter only" = "#D99C4C", "this and other filters" = lighten("#D99C4C", 0.55)),
                    breaks = c("this filter only", "this and other filters"), name = NULL) +
  scale_x_continuous(labels = short_num, expand = expansion(mult = c(0, 0.18))) +
  labs(x = "Sites flagged", y = NULL, title = sprintf("%s: %s sites, %s PASS (%s)", donor, short_num(n), short_num(n_pass),
                                                      pct(n_pass, n)),
       subtitle = "Sites flagged by each filter") +
  base_theme + theme(legend.position = "bottom", legend.key.size = unit(8, "pt"),
                     legend.text = element_text(size = 7), legend.margin = margin(0, 0, 0, 0))

legend <- get_plot_component(
  ggplot(data.table(fate = factor(fates, levels = fates), x = 1), aes(x, fill = fate)) + geom_bar() +
    scale_fill_manual(values = fate_col, name = "Site fate") +
    theme_cowplot(font_size = 9) + theme(legend.position = "bottom", legend.justification = "center"),
  "guide-box-bottom", return_all = TRUE)
if (is.list(legend) && !inherits(legend, "grob")) legend <- legend[[1]]

grid <- plot_grid(plotlist = c(list(overview), panels[FILTERS]), ncol = 4, align = "hv", axis = "tblr")
pdf(args[3], width = 16, height = 12.5)
print(plot_grid(grid, legend, ncol = 1, rel_heights = c(1, 0.04)))
invisible(dev.off())
