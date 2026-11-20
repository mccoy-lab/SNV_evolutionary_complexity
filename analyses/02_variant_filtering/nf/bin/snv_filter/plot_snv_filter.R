#!/usr/bin/env Rscript
# Effect of each SNV filter (rule snv_filter_plot)
#
# One panel per filter: the distribution of the statistic the filter thresholds, stacked by each site's fate
#   - removed by this filter only
#   - removed by this and other filters
#   - removed by other filters only
#   - PASS (no filter)
# with the threshold (dashed) or, for the VAF tests, the expected VAF of a germline or clonal variant (dotted), plus an
# overview panel of the sites each filter flags. Sites a filter does not test (NA statistic) are left out of its panel
# and counted in its subtitle.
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

cols <- c("filter", "hemizygous", "n_clones", "n_missing", "n_informative", "mean_depth", "pooled_vaf",
          "pgp_germline_prob", "rhobeta", "n_alt_clones", "n_carriers", "low_vaf", "median_gq", "median_gq_carriers",
          "pon", "noncarrier_q")
D <- fread(cmd = paste("gzip -dc", shQuote(args[1])), sep = "\t", select = cols, na.strings = "NA",
           colClasses = list(character = "filter"))
donor <- sub("\\.snv_filter_sites\\.tsv\\.gz$", "", basename(args[1]))

FILTERS <- c("depth", "germline", "pgp_germline", "bb_artifact", "uninformative", "low_vaf", "alt_in_noncarriers",
             "missing", "min_informative", "low_gq", "pon")
tagged <- paste0(";", D$filter, ";")
FLAG <- sapply(FILTERS, function(f) grepl(paste0(";", f, ";"), tagged, fixed = TRUE))
if (nrow(D) == 0) FLAG <- matrix(FALSE, 0, length(FILTERS), dimnames = list(NULL, FILTERS))

# colours and labels (as in plot_filter_alluvial.R)
greys <- sequential_hcl(7, palette = "Grays")
fates <- c("removed by this filter only", "removed by this and other filters", "removed by other filters only", "PASS")
fate_col <- setNames(c("#D99C4C", lighten("#D99C4C", 0.55), greys[5], "#201158"), fates)
short_num <- function(x) vapply(x, function(v) {
  if (is.na(v)) return(NA_character_)
  u <- if (abs(v) >= 999.5e3) c(1e6, "M") else if (abs(v) >= 999.5) c(1e3, "K") else c(1, "")
  w <- v / as.numeric(u[1])
  dg <- if (u[2] != "" && abs(w) < 9.95) 1 else 0
  sub("\\.0$", "", paste0(formatC(round(w, dg), format = "f", digits = dg, big.mark = ","))) |> paste0(u[2])
}, character(1))
# axis labels: plain numbers, powers of ten below 0.01 as 1e-4
num_lab <- function(b) vapply(b, function(v) {
  if (is.na(v)) NA_character_ else if (v != 0 && abs(v) < 0.01) sub("e-0*", "e-", format(v, scientific = TRUE))
  else format(v, scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
}, character(1))
pct <- function(k, of) if (of == 0) "0%" else sprintf("%.1f%%", 100 * k / of)
neglog10 <- function(p, cap) pmin(-log10(pmax(p, 10^-cap)), cap)
base_theme <- theme_cowplot(font_size = 8) +
  theme(plot.title = element_text(size = 9, face = "bold"), plot.subtitle = element_text(size = 7, colour = greys[2]),
        legend.position = "none", plot.margin = margin(6, 8, 6, 6))

# the sites of the current page (set by use_sites)
d <- flag <- is_pass <- n_flags <- n <- NULL
use_sites <- function(sel) {
  d <<- D[sel]
  flag <<- FLAG[sel, , drop = FALSE]
  is_pass <<- d$filter == "PASS"
  n_flags <<- rowSums(flag)
  n <<- nrow(d)
}
fate <- function(f) factor(ifelse(flag[, f], ifelse(n_flags == 1, fates[1], fates[2]),
                                  ifelse(is_pass, fates[4], fates[3])), levels = fates)
y_scale <- function(sqrt_y) scale_y_continuous(transform = if (sqrt_y) "sqrt" else "identity", labels = short_num,
                                               expand = expansion(mult = c(0, 0.05)))
title_of <- function(f) { k <- sum(flag[, f]); sprintf("%s: %s removed (%s)", f, short_num(k), pct(k, n)) }

# one panel: x = the filter's statistic (NA = not tested)
panel <- function(f, x, xlab, rule, thr = NULL, ref = NULL, binwidth = NULL, bins = 40, boundary = NULL, center = NULL,
                  closed = "right", transform = "identity", crop = FALSE, xlim = NULL, sqrt_y = FALSE, note = NULL,
                  breaks = waiver(), labels = num_lab) {
  dd <- data.table(x = x, fate = fate(f))
  untested <- sum(is.na(dd$x))
  dd <- dd[!is.na(x)]
  lim <- xlim
  if (crop && nrow(dd) > 0) {
    lim <- as.numeric(quantile(dd$x, c(0.0005, 0.9995), names = FALSE))
    off <- thr[thr < lim[1] | thr > lim[2]]
    out <- sum(dd$x < lim[1] | dd$x > lim[2])
    note <- c(note, if (length(off)) paste0("threshold ", paste(off, collapse = ", "), " off the axis"),
              if (out > 0) paste0(short_num(out), " sites beyond the axis"))
    thr <- setdiff(thr, off)
  }
  sub <- paste(c(rule, if (untested > 0) paste0(short_num(untested), " sites not tested, not shown"), note),
               collapse = "\n")
  g <- ggplot(dd, aes(x, fill = fate)) +
    geom_histogram(binwidth = binwidth, bins = bins, boundary = boundary, center = center, closed = closed, colour = NA,
                   position = position_stack(reverse = TRUE)) +
    scale_fill_manual(values = fate_col, drop = FALSE) +
    scale_x_continuous(transform = transform, breaks = breaks, labels = labels) +
    y_scale(sqrt_y) +
    labs(x = xlab, y = if (sqrt_y) "Sites (square-root scale)" else "Sites", title = title_of(f), subtitle = sub) +
    base_theme
  if (length(thr)) g <- g + geom_vline(xintercept = thr, linetype = "dashed", linewidth = 0.35, colour = greys[1])
  if (length(ref)) g <- g + geom_vline(xintercept = ref, linetype = "dotted", linewidth = 0.45, colour = greys[1])
  if (!is.null(lim)) g <- g + coord_cartesian(xlim = lim)
  g
}

# one panel for a categorical statistic
bar_panel <- function(f, x, xlab, rule) {
  dd <- data.table(x = x, fate = fate(f))
  ggplot(dd[!is.na(x)], aes(x, fill = fate)) +
    geom_bar(width = 0.8, position = position_stack(reverse = TRUE)) +
    scale_x_discrete(drop = FALSE) +
    scale_fill_manual(values = fate_col, drop = FALSE) +
    y_scale(FALSE) +
    labs(x = xlab, y = "Sites", title = title_of(f), subtitle = rule) +
    base_theme
}

# carriers / informative clones, grouped: 0, (0, 0.05], (0.05, 0.1], then tenths, and all (every informative clone)
carrier_cat <- function(k, of) {
  br <- c(0, 0.05, seq(0.1, 1, 0.1))
  mid <- sprintf("%s-%s", num_lab(head(br, -1)), num_lab(br[-1]))
  lev <- c("0", mid, "all")
  r <- as.numeric(k) / as.numeric(of)
  grp <- cut(r, br, labels = mid, include.lowest = FALSE)
  factor(ifelse(of == 0, NA, ifelse(k == 0, "0", ifelse(k == of, "all", as.character(grp)))), levels = lev)
}

# hemizygous sites are tested against VAF 0.95 instead of 0.5: their VAF is scaled by 0.5 / 0.95 to share the axis
vaf_x <- function(v) v * ifelse(d$hemizygous == 1, 0.5 / 0.95, 1)
logit_breaks <- c(1e-6, 1e-4, 0.01, 0.5, 0.99, 0.9999, 1 - 1e-6)

page <- function(heading) {
  hemi <- d$hemizygous == 1
  n_hemi <- sum(hemi)
  panels <- list()

  # depth: hemizygous sites have their bounds halved, so their depth is doubled here to share one threshold
  panels$depth <- panel("depth", pmax(d$mean_depth * ifelse(hemi, 2, 1), 0.5), "Mean depth over clones (log scale)",
                        sprintf("removed: mean depth <= %g or >= %g", P$min_depth, P$max_depth),
                        thr = c(P$min_depth, P$max_depth), transform = "log10", binwidth = 0.05,
                        boundary = log10(P$min_depth), crop = TRUE,
                        note = if (n_hemi > 0) paste0(short_num(n_hemi), " hemizygous sites: depth x2"))

  vaf_note <- if (n_hemi > 0) paste0(short_num(n_hemi), " hemizygous sites: VAF x0.5/0.95")
  panels$germline <- panel("germline", vaf_x(d$pooled_vaf), "Pooled VAF over clones",
                           sprintf("removed: VAF not clearly below 0.5 (dotted; binomial log10 q >= %g)",
                                   P$germline_log10q),
                           ref = 0.5, binwidth = 0.02, boundary = 0, xlim = c(0, 1), note = vaf_note)

  pgp <- d$pgp_germline_prob
  panels$pgp_germline <- panel("pgp_germline", qlogis(pmin(pmax(pgp, 1e-6), 1 - 1e-6)),
                               "pGermlinePoly germline probability (logit scale, clamped to 1e-6)",
                               sprintf("removed: probability > %g", P$pgp_germline), thr = qlogis(P$pgp_germline),
                               binwidth = 0.5, boundary = qlogis(P$pgp_germline),
                               breaks = qlogis(logit_breaks), labels = num_lab(logit_breaks))

  rho <- ifelse(d$n_alt_clones >= 2, pmax(d$rhobeta, 1e-6), NA)
  n_floor <- sum(rho <= 1e-6, na.rm = TRUE)
  panels$bb_artifact <- panel("bb_artifact", rho, "Beta-binomial overdispersion rho (log scale)",
                              sprintf("removed: rho <= %g, sites with >= 2 clones with alt reads", P$max_rho),
                              thr = P$max_rho, transform = "log10", binwidth = 0.1, boundary = log10(P$max_rho),
                              note = if (n_floor > 0) paste0(short_num(n_floor), " sites at the 1e-6 floor (left spike)"))

  panels$uninformative <- bar_panel("uninformative", carrier_cat(d$n_carriers, d$n_informative),
                                    "Carriers / informative clones",
                                    "removed: no carrier clone or every informative clone a carrier") +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))

  panels$low_vaf <- panel("low_vaf", vaf_x(d$low_vaf), "Pooled VAF of clones with alt reads",
                          sprintf("removed: VAF clearly below 0.5 (dotted; binomial p <= %g)", P$low_vaf_p),
                          ref = 0.5, binwidth = 0.02, boundary = 0, xlim = c(0, 1), note = vaf_note)

  cap_n <- 20
  panels$alt_in_noncarriers <- panel("alt_in_noncarriers", neglog10(d$noncarrier_q, cap_n),
                                     sprintf("-log10 q, excess alt reads in non-carriers (capped at %d)", cap_n),
                                     sprintf("removed: q < %g", P$noncarrier_q), thr = -log10(P$noncarrier_q),
                                     boundary = -log10(P$noncarrier_q), binwidth = 0.5, sqrt_y = TRUE)

  panels$missing <- panel("missing", d$n_missing / pmax(d$n_clones, 1), "Fraction of clones missing (incl. CNA-masked)",
                          sprintf("removed: fraction >= %g", P$max_missing), thr = P$max_missing,
                          binwidth = 0.025, boundary = P$max_missing, closed = "left", crop = TRUE, sqrt_y = TRUE)

  panels$min_informative <- panel("min_informative", d$n_informative, "Informative clones",
                                  sprintf("removed: fewer than %g", P$min_informative),
                                  thr = P$min_informative - 0.5, center = 0, sqrt_y = TRUE,
                                  binwidth = max(1, ceiling(max(d$n_informative, 1, na.rm = TRUE) / 60)))

  gq <- pmin(d$median_gq, d$median_gq_carriers, na.rm = TRUE)
  n_cap <- sum(gq >= 99, na.rm = TRUE)
  panels$low_gq <- panel("low_gq", gq, "Lower of median GQ (all clones, carriers)",
                         sprintf("removed: either median < %g", P$min_gq), thr = P$min_gq, binwidth = 1,
                         boundary = P$min_gq, closed = "left",
                         note = if (n_cap > 0) paste0(short_num(n_cap), " sites at the GQ cap of 99 (right spike)"))

  panels$pon <- bar_panel("pon", factor(ifelse(d$pon == 1, "in PON", "not in PON"), levels = c("not in PON", "in PON")),
                          NULL, "removed: site in the panel of normals")

  # overview: sites flagged by each filter, alone or with others
  ov <- rbindlist(lapply(FILTERS, function(f) data.table(
    filter = f, what = fates[1:2], k = c(sum(flag[, f] & n_flags == 1), sum(flag[, f] & n_flags > 1)))))
  ov[, filter := factor(filter, levels = rev(FILTERS))]
  ov[, what := factor(what, levels = rev(fates[1:2]))]
  tot <- ov[, .(k = sum(k)), by = filter]
  n_pass <- sum(is_pass)
  overview <- ggplot(ov, aes(k, filter, fill = what)) +
    geom_col(width = 0.75) +
    geom_text(data = tot, aes(k, filter, label = short_num(k)), inherit.aes = FALSE, hjust = -0.15, size = 2.3,
              colour = greys[1]) +
    scale_fill_manual(values = fate_col) +
    scale_x_continuous(labels = short_num, expand = expansion(mult = c(0, 0.18))) +
    labs(x = "Sites flagged", y = NULL,
         title = sprintf("%s: %s sites, %s PASS (%s)", donor, short_num(n), short_num(n_pass), pct(n_pass, n)),
         subtitle = heading) +
    base_theme

  plot_grid(plotlist = c(list(overview), panels[FILTERS]), ncol = 4, align = "hv", axis = "tblr")
}

legend <- get_plot_component(
  ggplot(data.table(fate = factor(fates, levels = fates), x = 1), aes(x, fill = fate)) + geom_bar() +
    scale_fill_manual(values = fate_col, name = "Site fate") +
    theme_cowplot(font_size = 9) + theme(legend.position = "bottom", legend.justification = "center"),
  "guide-box-bottom", return_all = TRUE)
if (is.list(legend) && !inherits(legend, "grob")) legend <- legend[[1]]

pdf(args[3], width = 16, height = 12.5)
use_sites(rep(TRUE, nrow(D)))
print(plot_grid(page("Sites flagged by each filter"), legend, ncol = 1, rel_heights = c(1, 0.04)))
invisible(dev.off())
