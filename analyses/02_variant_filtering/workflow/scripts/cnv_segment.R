# Segment each CNV signal (logr, mbaf_excess, het_loss) per clone with CBS (DNAcopy).
# Segments only propose breakpoints; cnv_posterior.R decides which segments are CNVs.

log <- file(snakemake@log[[1]], open = "wt")
sink(log, type = "message")
sink(log, type = "output")

suppressPackageStartupMessages(library(DNAcopy))

cnv <- snakemake@params[["cnv"]]
contigs <- unlist(snakemake@params[["contigs"]])
signals <- c("logr", "mbaf_excess", "het_loss")

bins <- read.delim(gzfile(snakemake@input[["bins"]]), stringsAsFactors = FALSE)
# genome order (config contig order, then bin index) so presorted = TRUE below is valid
bins <- bins[order(match(bins$chrom, contigs), bins$bin), ]
# bin index -> genomic coordinates, for converting CBS (see DNAcopy doc) bin positions back to bp
bin_info <- unique(bins[, c("chrom", "bin", "start", "end")])

segments <- list()
for (s in unique(bins$sample)) {
    d <- bins[bins$sample == s, ]
    for (sig in signals) {
        y <- d[[sig]]
        # too few non-missing bins (e.g. allelic signals at very low coverage) to segment
        if (sum(!is.na(y)) < 4) next
        # positions are bin indices, so segment lengths count bins (not bp); CBS drops NA bins itself.
        # data.type "logratio" only means a continuous signal; it is used for all three signals.
        cna <- CNA(y, d$chrom, d$bin, data.type = "logratio", sampleid = s, presorted = TRUE)
        # min.width = 2: every segment spans at least 2 non-missing bins
        seg <- segment(cna, alpha = cnv[["segmentation"]][["alpha"]], min.width = 2, verbose = 0)$output
        # first and last bin of each segment -> bp start (0-based) and end
        key <- match(paste(seg$chrom, seg$loc.start), paste(bin_info$chrom, bin_info$bin))
        key_end <- match(paste(seg$chrom, seg$loc.end), paste(bin_info$chrom, bin_info$bin))
        segments[[length(segments) + 1]] <- data.frame(
            sample = s, signal = sig, chrom = seg$chrom,
            start = bin_info$start[key], end = bin_info$end[key_end],
            start_bin = seg$loc.start, end_bin = seg$loc.end,
            n_bins = seg$num.mark, seg_mean = round(seg$seg.mean, 4))
    }
}
# empty table with the same columns when nothing could be segmented
seg_df <- if (length(segments)) do.call(rbind, segments) else
    data.frame(sample = character(), signal = character(), chrom = character(), start = numeric(),
               end = numeric(), start_bin = integer(), end_bin = integer(), n_bins = integer(),
               seg_mean = numeric())
# write coordinates without scientific notation (R prints 1e+07 otherwise)
seg_df$start <- format(seg_df$start, scientific = FALSE, trim = TRUE)
seg_df$end <- format(seg_df$end, scientific = FALSE, trim = TRUE)
seg_df$seg_mean <- format(seg_df$seg_mean, scientific = FALSE, trim = TRUE, drop0trailing = TRUE)
write.table(seg_df, snakemake@output[["segments"]], sep = "\t", quote = FALSE, row.names = FALSE)
message(nrow(seg_df), " segments")
