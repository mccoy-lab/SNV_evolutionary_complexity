# Segment each CNV signal per clone with CBS (DNAcopy), flag segments, and write a padded mask BED.
# A segment is flagged when it spans >= min_bins bins and any of:
#   |mean logr| > abs_log_ratio, mean mbaf_excess > mirrored_baf_excess, mean het_loss > het_loss_frac
# Overrides per clone: `add` regions are always masked; auto-called regions overlapping `drop` are removed.

log <- file(snakemake@log[[1]], open = "wt")
sink(log, type = "message")
sink(log, type = "output")

suppressPackageStartupMessages(library(DNAcopy))

cnv <- snakemake@params[["cnv"]]
call <- cnv[["call"]]
contigs <- unlist(snakemake@params[["contigs"]])
overrides <- snakemake@params[["overrides"]]
signals <- c(logr = "abs_log_ratio", mbaf_excess = "mirrored_baf_excess", het_loss = "het_loss_frac")

bins <- read.delim(gzfile(snakemake@input[["bins"]]), stringsAsFactors = FALSE)
bins <- bins[order(match(bins$chrom, contigs), bins$bin), ]
samples <- unique(bins$sample)
bin_info <- unique(bins[, c("chrom", "bin", "start", "end")])

parse_regions <- function(x) {
    if (length(x) == 0) return(data.frame(chrom = character(), start = numeric(), end = numeric()))
    m <- regmatches(x, regexec("^([^:]+):([0-9]+)-([0-9]+)$", unlist(x)))
    bad <- lengths(m) != 4
    if (any(bad)) stop("Bad override region(s), expected chr:start-end: ", paste(unlist(x)[bad], collapse = ", "))
    data.frame(chrom = sapply(m, `[`, 2), start = as.numeric(sapply(m, `[`, 3)) - 1,
               end = as.numeric(sapply(m, `[`, 4)), stringsAsFactors = FALSE)
}

merge_intervals <- function(df) {
    if (nrow(df) == 0) return(df)
    df <- df[order(match(df$chrom, contigs), df$start), ]
    out <- df[1, ]
    for (i in seq_len(nrow(df))[-1]) {
        last <- nrow(out)
        if (df$chrom[i] == out$chrom[last] && df$start[i] <= out$end[last]) {
            out$end[last] <- max(out$end[last], df$end[i])
            out$reason[last] <- paste(unique(c(strsplit(out$reason[last], ",")[[1]],
                                               strsplit(df$reason[i], ",")[[1]])), collapse = ",")
        } else {
            out <- rbind(out, df[i, ])
        }
    }
    out
}

segments <- list()
masks <- list()
for (s in samples) {
    d <- bins[bins$sample == s, ]
    sample_masks <- list()
    for (sig in names(signals)) {
        y <- d[[sig]]
        if (sum(!is.na(y)) < 2 * call[["min_bins"]]) next
        cna <- CNA(y, d$chrom, d$bin, data.type = "logratio", sampleid = s, presorted = TRUE)
        seg <- segment(cna, alpha = cnv[["segmentation"]][["alpha"]], min.width = 2, verbose = 0)$output
        thr <- call[[signals[[sig]]]]
        value <- if (sig == "logr") abs(seg$seg.mean) else seg$seg.mean
        seg$flagged <- seg$num.mark >= call[["min_bins"]] & !is.na(value) & value > thr
        seg$start <- bin_info$start[match(paste(seg$chrom, seg$loc.start), paste(bin_info$chrom, bin_info$bin))]
        seg$end <- bin_info$end[match(paste(seg$chrom, seg$loc.end), paste(bin_info$chrom, bin_info$bin))]
        segments[[length(segments) + 1]] <- data.frame(
            sample = s, signal = sig, chrom = seg$chrom, start = seg$start, end = seg$end,
            n_bins = seg$num.mark, seg_mean = round(seg$seg.mean, 4), flagged = seg$flagged)
        f <- seg[seg$flagged, ]
        if (nrow(f) > 0) {
            sample_masks[[length(sample_masks) + 1]] <- data.frame(
                chrom = f$chrom, start = pmax(0, f$start - cnv[["pad_bp"]]),
                end = f$end + cnv[["pad_bp"]], reason = sig, stringsAsFactors = FALSE)
        }
    }
    m <- if (length(sample_masks)) do.call(rbind, sample_masks) else
        data.frame(chrom = character(), start = numeric(), end = numeric(), reason = character())
    o <- overrides[[s]]
    drop <- parse_regions(o[["drop"]])
    if (nrow(m) > 0 && nrow(drop) > 0) {
        hit <- sapply(seq_len(nrow(m)), function(i)
            any(drop$chrom == m$chrom[i] & drop$start < m$end[i] & drop$end > m$start[i]))
        m <- m[!hit, ]
    }
    add <- parse_regions(o[["add"]])
    if (nrow(add) > 0) m <- rbind(m, data.frame(add, reason = "manual"))
    m <- merge_intervals(m)
    if (nrow(m) > 0) masks[[length(masks) + 1]] <- data.frame(m[, c("chrom", "start", "end")], sample = s, reason = m$reason)
}
unknown <- setdiff(names(overrides), samples)
if (length(unknown)) message("Overrides for clones not in the QC-passing set: ", paste(unknown, collapse = ", "))

seg_df <- if (length(segments)) do.call(rbind, segments) else
    data.frame(sample = character(), signal = character(), chrom = character(), start = numeric(),
               end = numeric(), n_bins = integer(), seg_mean = numeric(), flagged = logical())
write.table(seg_df, snakemake@output[["segments"]], sep = "\t", quote = FALSE, row.names = FALSE)
mask_df <- if (length(masks)) do.call(rbind, masks) else
    data.frame(chrom = character(), start = numeric(), end = numeric(), sample = character(), reason = character())
mask_df$start <- format(mask_df$start, scientific = FALSE, trim = TRUE)
mask_df$end <- format(mask_df$end, scientific = FALSE, trim = TRUE)
write.table(mask_df, snakemake@output[["bed"]], sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

# One page per clone: three signals across the genome, segment means in red, masked regions shaded
chrom_len <- tapply(bin_info$end, bin_info$chrom, max)
chrom_len <- chrom_len[contigs[contigs %in% names(chrom_len)]]
offset <- setNames(c(0, cumsum(as.numeric(chrom_len)))[seq_along(chrom_len)], names(chrom_len))
gpos <- function(chrom, x) offset[chrom] + x
ylims <- list(logr = c(-1.5, 1.5), mbaf_excess = c(-0.2, 0.5), het_loss = c(0, 1))

pdf(snakemake@output[["pdf"]], width = 14, height = 8)
for (s in samples) {
    d <- bins[bins$sample == s, ]
    sm <- mask_df[mask_df$sample == s, ]
    par(mfrow = c(3, 1), mar = c(2, 4, 2, 1), oma = c(1, 0, 2, 0))
    for (sig in names(signals)) {
        x <- gpos(d$chrom, (d$start + d$end) / 2)
        plot(x, pmin(pmax(d[[sig]], ylims[[sig]][1]), ylims[[sig]][2]), pch = 16, cex = 0.3,
             col = "grey40", ylim = ylims[[sig]], xaxt = "n", xlab = "", ylab = sig, xaxs = "i")
        if (nrow(sm) > 0) rect(gpos(sm$chrom, as.numeric(sm$start)), ylims[[sig]][1],
                               gpos(sm$chrom, as.numeric(sm$end)), ylims[[sig]][2],
                               col = adjustcolor("orange", 0.25), border = NA)
        ss <- seg_df[seg_df$sample == s & seg_df$signal == sig, ]
        if (nrow(ss) > 0) segments(gpos(ss$chrom, ss$start), ss$seg_mean, gpos(ss$chrom, ss$end),
                                   ss$seg_mean, col = "red", lwd = 2)
        thr <- call[[signals[[sig]]]]
        abline(h = if (sig == "logr") c(-thr, thr) else thr, lty = 2, col = "steelblue")
        abline(v = offset[-1], col = "grey80")
        axis(1, at = offset + chrom_len / 2, labels = sub("^chr", "", names(chrom_len)), tick = FALSE, cex.axis = 0.7)
    }
    mtext(sprintf("%s  (%d masked regions)", s, nrow(sm)), outer = TRUE, cex = 1.1)
}
invisible(dev.off())
