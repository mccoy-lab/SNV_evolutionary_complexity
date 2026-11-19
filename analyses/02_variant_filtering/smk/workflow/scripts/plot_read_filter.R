#!/usr/bin/env Rscript
# Effect of each read-level flag (rule read_filter_plot)
#
# One panel per flag: the distribution of the mutant-read metric it thresholds, over the snv_filter PASS alleles,
# stacked by each allele's fate (removed by this flag / by another flag / PASS), with the threshold (dashed).
# Flags turned off in the config (null) are drawn without a threshold, to help choose one.
# Plus an overview of the alleles each flag removes, and the mutant- vs REF-read alignment-score deficit.
#
# Usage: Rscript plot_read_filter.R <read_metrics.tsv.gz> <settings.json> <out.pdf>

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(cowplot)
  library(colorspace)
})

args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3)
parse_flat_json <- function(txt) {
  # flat JSON object of numbers or null -> named list (null -> NA)
  txt <- gsub("[{}\" ]", "", txt)
  kv <- strsplit(strsplit(txt, ",")[[1]], ":")
  setNames(lapply(kv, function(x) suppressWarnings(as.numeric(x[2]))), vapply(kv, `[`, "", 1))
}
P <- parse_flat_json(args[2])
d <- fread(cmd = paste("gzip -dc", shQuote(args[1])), sep = "\t", na.strings = "NA",
           colClasses = list(character = c("chrom", "filter")))
donor <- sub("\\.read_metrics\\.tsv\\.gz$", "", basename(args[1]))
n <- nrow(d)

FLAGS <- c("few_mut_reads", "asmd", "clpm", "mut_mapq", "read_end", "low_bq", "strand")
on <- c(few_mut_reads = !is.na(P$min_mut_reads), asmd = !is.na(P$max_as_deficit), clpm = !is.na(P$max_clip_median),
        mut_mapq = !is.na(P$min_mut_mapq), read_end = !is.na(P$min_pos_median), low_bq = !is.na(P$min_bq25_frac),
        strand = !is.na(P$strand_min_frac))
tagged <- paste0(";", d$filter, ";")
flag <- sapply(FLAGS, function(f) grepl(paste0(";", f, ";"), tagged, fixed = TRUE))
if (n == 0) flag <- matrix(FALSE, 0, length(FLAGS), dimnames = list(NULL, FLAGS))
is_pass <- d$filter == "PASS"
n_flags <- rowSums(flag)

# colours and labels (as in plot_snv_filter.R)
greys <- sequential_hcl(7, palette = "Grays")
fates <- c("removed by this flag", "removed by another flag", "PASS")
fate_col <- setNames(c("#D99C4C", greys[5], "#201158"), fates)
short_num <- function(x) vapply(x, function(v) {
  if (is.na(v)) return(NA_character_)
  u <- if (abs(v) >= 999.5e3) c(1e6, "M") else if (abs(v) >= 999.5) c(1e3, "K") else c(1, "")
  w <- v / as.numeric(u[1])
  dg <- if (u[2] != "" && abs(w) < 9.95) 1 else 0
  sub("\\.0$", "", paste0(formatC(round(w, dg), format = "f", digits = dg, big.mark = ","))) |> paste0(u[2])
}, character(1))
int_breaks <- function(l) { b <- pretty(l); b[b == round(b)] }   # counts: whole numbers only
pct <- function(k, of) if (of == 0) "0%" else sprintf("%.1f%%", 100 * k / of)
fate <- function(f) factor(ifelse(flag[, f], fates[1], ifelse(is_pass, fates[3], fates[2])), levels = fates)
base_theme <- theme_cowplot(font_size = 8) +
  theme(plot.title = element_text(size = 9, face = "bold"), plot.subtitle = element_text(size = 7, colour = greys[2]),
        legend.position = "none", plot.margin = margin(6, 8, 6, 6))

panel <- function(f, x, xlab, rule, thr, binwidth = NULL, bins = 40, boundary = NULL, center = NULL,
                  transform = "identity") {
  dd <- data.table(x = x, fate = fate(f))
  untested <- sum(is.na(dd$x))
  dd <- dd[!is.na(x)]
  k <- sum(flag[, f])
  title <- if (on[[f]]) sprintf("%s: %s removed (%s)", f, short_num(k), pct(k, n)) else sprintf("%s: off", f)
  sub <- paste(c(if (on[[f]]) rule else "flag off (threshold null in config.yaml)",
                 if (untested > 0) paste0(short_num(untested), " alleles not tested, not shown")), collapse = "\n")
  g <- ggplot(dd, aes(x, fill = fate)) +
    geom_histogram(binwidth = binwidth, bins = bins, boundary = boundary, center = center, colour = NA,
                   position = position_stack(reverse = TRUE)) +
    scale_fill_manual(values = fate_col, drop = FALSE) +
    scale_x_continuous(transform = transform) +
    scale_y_continuous(breaks = int_breaks, labels = short_num, expand = expansion(mult = c(0, 0.05))) +
    labs(x = xlab, y = "Alleles", title = title, subtitle = sub) +
    base_theme
  if (on[[f]]) g <- g + geom_vline(xintercept = thr, linetype = "dashed", linewidth = 0.35, colour = greys[1])
  g
}

panels <- list()
panels$few_mut_reads <- panel("few_mut_reads", pmax(d$n_mut_reads, 0.5), "Mutant reads in the carriers (log scale)",
                              sprintf("removed: fewer than %g", P$min_mut_reads), P$min_mut_reads - 0.5,
                              transform = "log10")
panels$asmd <- panel("asmd", d$as_deficit_median, "Median (read length - AS) of mutant reads",
                     sprintf("removed: > %g (CaVEMan ASMD)", P$max_as_deficit), P$max_as_deficit + 0.25,
                     binwidth = 1, center = 0)
panels$clpm <- panel("clpm", d$clip_median, "Median soft-clipped bases of mutant reads",
                     sprintf("removed: > %g (CaVEMan CLPM)", P$max_clip_median), P$max_clip_median + 0.25,
                     binwidth = 1, center = 0)
panels$mut_mapq <- panel("mut_mapq", d$mapq_median, "Median MAPQ of mutant reads",
                         sprintf("removed: < %g", P$min_mut_mapq), P$min_mut_mapq, binwidth = 2, boundary = 0)
panels$read_end <- panel("read_end", d$pos_median, "Median distance of the mutant base from the nearer read end",
                         sprintf("removed: < %g", P$min_pos_median), P$min_pos_median, binwidth = 2, boundary = 0)
panels$low_bq <- panel("low_bq", d$bq25_frac, "Share of mutant bases with base quality >= 25",
                       sprintf("removed: < %g", P$min_bq25_frac), P$min_bq25_frac, binwidth = 0.025, boundary = 0)
tot <- d$fwd + d$rev
minor <- ifelse(d$n_mut_reads >= P$strand_min_reads & tot > 0, pmin(d$fwd, d$rev) / tot, NA)
panels$strand <- panel("strand", minor,
                       sprintf("Minor-strand share of mutant reads (alleles with >= %g)", P$strand_min_reads),
                       sprintf("removed: < %g", P$strand_min_frac), P$strand_min_frac, binwidth = 0.025, boundary = 0)

# mutant vs REF reads: alignment-score deficit (above the diagonal: mutant reads align worse).
sc <- d[!is.na(as_deficit_median) & !is.na(ref_as_deficit_median),
        .(x = round(ref_as_deficit_median), y = round(as_deficit_median),
          fate = factor(ifelse(filter == "PASS", "PASS", "removed"), levels = c("removed", "PASS")))]
sc <- sc[, .(k = .N), by = .(x, y, fate)]
# axes cropped to where 99% of alleles fall on both axes (a long tail would squeeze the rest into a corner)
q99 <- function(v, w) { o <- order(v); v[o][which(cumsum(w[o]) >= 0.99 * sum(w))[1]] }
top <- if (nrow(sc)) max(q99(sc$x, sc$k), q99(sc$y, sc$k), if (on[["asmd"]]) P$max_as_deficit + 2) else 1
n_out <- sc[x > top | y > top, sum(k)]
lim <- c(-0.5, top + 0.5)
scatter <- ggplot(sc, aes(x, y, fill = k)) +
  geom_tile(width = 1, height = 1) +
  geom_abline(slope = 1, intercept = 0, linewidth = 0.3, colour = greys[4]) +
  (if (nrow(sc)) facet_wrap(~fate, nrow = 1, drop = FALSE)) +
  scale_fill_continuous_sequential(palette = "Purples 3", begin = 0.2, transform = "log10", labels = short_num, name = "Alleles") +
  coord_equal(xlim = lim, ylim = lim, expand = FALSE) +
  labs(x = "Median (read length - AS), REF reads", y = "Median (read length - AS), mutant reads",
       title = "Mutant vs REF reads in the carriers", subtitle = paste0("Above the diagonal: mutant reads align worse",
                         if (n_out > 0) paste0("\n", short_num(n_out), " alleles beyond the axes, not shown"))) +
  base_theme + theme(legend.position = "right", legend.text = element_text(size = 6),
                     legend.title = element_text(size = 7), legend.key.width = unit(6, "pt"),
                     strip.background = element_blank(), strip.text = element_text(size = 7))
if (on[["asmd"]]) scatter <- scatter + geom_hline(yintercept = P$max_as_deficit + 0.5, linetype = "dashed",
                                                  linewidth = 0.35, colour = greys[1])

# overview: alleles removed by each flag that is on, by that flag alone or with others
used <- FLAGS[on]
ov <- rbindlist(lapply(used, function(f) data.table(
  flag = f, what = c("this flag only", "this and other flags"),
  k = c(sum(flag[, f] & n_flags == 1), sum(flag[, f] & n_flags > 1)))))
if (nrow(ov) == 0) ov <- data.table(flag = character(), what = character(), k = numeric())
ov[, flag := factor(flag, levels = rev(used))]
ov[, what := factor(what, levels = c("this and other flags", "this flag only"))]
tot_ov <- ov[, .(k = sum(k)), by = flag]
n_pass <- sum(is_pass)
overview <- ggplot(ov, aes(k, flag, fill = what)) +
  geom_col(width = 0.75) +
  geom_text(data = tot_ov, aes(k, flag, label = short_num(k)), inherit.aes = FALSE, hjust = -0.15, size = 2.3,
            colour = greys[1]) +
  scale_fill_manual(values = c("this flag only" = "#D99C4C", "this and other flags" = lighten("#D99C4C", 0.55)),
                    breaks = c("this flag only", "this and other flags"), name = NULL) +
  scale_x_continuous(breaks = int_breaks, labels = short_num, expand = expansion(mult = c(0, 0.18))) +
  labs(x = "Alleles flagged", y = NULL,
       title = sprintf("%s: %s snv_filter PASS alleles, %s PASS (%s)", donor, short_num(n), short_num(n_pass),
                       pct(n_pass, n)),
       subtitle = "Alleles flagged by each read-level flag that is on") +
  base_theme + theme(legend.position = "bottom", legend.key.size = unit(8, "pt"),
                     legend.text = element_text(size = 7), legend.margin = margin(0, 0, 0, 0))

legend <- get_plot_component(
  ggplot(data.table(fate = factor(fates, levels = fates), x = 1), aes(x, fill = fate)) + geom_bar() +
    scale_fill_manual(values = fate_col, name = "Allele fate") +
    theme_cowplot(font_size = 9) + theme(legend.position = "bottom", legend.justification = "center"),
  "guide-box-bottom", return_all = TRUE)
if (is.list(legend) && !inherits(legend, "grob")) legend <- legend[[1]]

grid <- plot_grid(plotlist = c(list(overview), panels[FLAGS], list(scatter)), ncol = 3, align = "hv", axis = "tblr")
pdf(args[3], width = 13, height = 13)
print(plot_grid(grid, legend, ncol = 1, rel_heights = c(1, 0.035)))
invisible(dev.off())
