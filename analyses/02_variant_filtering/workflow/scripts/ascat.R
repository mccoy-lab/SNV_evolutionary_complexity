# ASCAT fit for one clone, following the ASCAT v3 HTS workflow:
#   prepareHTS -> loadData -> correctLogR (GC, RT) -> [predictGermlineGenotypes] -> aspcf -> runAscat -> metrics
# mode = matched:   logR/BAF relative to the donor's ASCAT normal (one library, or several pooled by the
#                   ascat_pooled_normal rule); germline hets come from the normal's BAF
# mode = unmatched: ASCAT tumour-only mode (no normal BAM); germline hets predicted with ascat.predictGermlineGenotypes
# Allele counts come from the ascat_allele_counts rule, so prepareHTS skips alleleCounter.
#
# segments: one row per aspcf segment, BED-like (0-based start, chr-prefixed), with its logR and BAF evidence;
#   flag = strong evidence of a copy-number change
# metrics:  ascat.metrics plus mode, normal, median locus depth, baf_used, fit_ok, nonaberrant and flagged totals

## setup: send R output and messages (ASCAT prints progress with both) to the rule's log
log <- file(snakemake@log[[1]], open = "wt")
sink(log)
sink(log, type = "message")
suppressPackageStartupMessages({ library(ASCAT); library(data.table) })

## inputs from the rule
# settings: config ascat block with the donor's overrides (mode, normal, normal_samples) from ascat_settings()
# normal:   name prepareHTS uses to find the normal's counts (a library, or <donor>_pooled_normal); NA if unmatched
# prep:     tumour/normal logR and BAF files that prepareHTS writes and loadData reads, kept in the clone's output dir
s <- snakemake@params$settings
sample <- snakemake@wildcards$sample
matched <- s$mode == "matched"
normal <- if (matched) s$normal else NA
gender <- snakemake@params$gender
out_dir <- normalizePath(dirname(snakemake@output$segments))
counts_dir <- dirname(snakemake@input$tumour[[1]])
prep <- file.path(out_dir, paste0(sample, c("_tumourLogR.txt", "_tumourBAF.txt", "_normalLogR.txt", "_normalBAF.txt")))
abs_prefix <- function(p) file.path(normalizePath(dirname(p)), basename(p))  # prefixes are not files
alleles_prefix <- abs_prefix(snakemake@params$alleles_prefix)
loci_prefix <- abs_prefix(snakemake@params$loci_prefix)

## logR and BAF; prepareHTS reads <name>_alleleFrequencies_chr<CHR>.txt from the working directory
wd <- setwd(counts_dir)
ascat.prepareHTS(
    tumourseqfile = snakemake@params$tumour_bam,
    normalseqfile = if (matched) snakemake@params$normal_bam else NA,
    tumourname = sample, 
    normalname = normal,
    allelecounter_exe = "alleleCounter", 
    alleles.prefix = alleles_prefix, 
    loci.prefix = loci_prefix,
    gender = gender, 
    genomeVersion = "hg38", 
    chrom_names = c(1:22, "X"),
    tumourLogR_file = prep[1], 
    tumourBAF_file = prep[2], 
    normalLogR_file = prep[3], 
    normalBAF_file = prep[4],
    minCounts = s$min_counts, 
    min_base_qual = s$min_base_qual, 
    min_map_qual = s$min_map_qual,
    skip_allele_counting_tumour = TRUE, 
    skip_allele_counting_normal = TRUE, 
    seed = s$seed
)
setwd(wd)

## fit
# Load logR/BAF (germline files only in matched mode) and plot them before and after correcting logR for
# GC content and replication timing.
ascat.bc <- ascat.loadData(
    Tumor_LogR_file = prep[1], 
    Tumor_BAF_file = prep[2],
    Germline_LogR_file = if (matched) prep[3] else NULL, 
    Germline_BAF_file = if (matched) prep[4] else NULL,
    gender = gender, 
    genomeVersion = "hg38"
)
ascat.plotRawData(ascat.bc, img.dir = out_dir, img.prefix = "before_correction_")
ascat.bc <- ascat.correctLogR(ascat.bc, GCcontentfile = snakemake@input$gc, replictimingfile = snakemake@input$rt)
ascat.plotRawData(ascat.bc, img.dir = out_dir, img.prefix = "after_correction_")
# Germline hets: aspcf takes them from the normal's BAF when gg is NULL (matched); unmatched mode predicts them
# from the clone's own BAF with the platform preset.
gg <- if (matched) NULL else ascat.predictGermlineGenotypes(ascat.bc, platform = s$platform, img.dir = out_dir)
# Allele-specific segmentation of logR and BAF (BAF at germline hets only)
ascat.bc <- ascat.aspcf(ascat.bc, ascat.gg = gg, penalty = s$penalty, out.dir = out_dir, seed = s$seed)
ascat.plotSegmentedData(ascat.bc, img.dir = out_dir)
# Purity/ploidy search within the configured bounds, then integer allele-specific copy number per segment
# (gamma = 1 for sequencing data); write_segments also writes ASCAT's own segment files to out_dir
ascat.output <- ascat.runAscat(
    ascat.bc, 
    gamma = s$gamma, 
    min_purity = s$min_purity, 
    max_purity = s$max_purity,
    min_ploidy = s$min_ploidy, 
    max_ploidy = s$max_ploidy, 
    img.dir = out_dir, 
    write_segments = TRUE
)
qc <- ascat.metrics(ascat.bc, ascat.output)
save(ascat.bc, ascat.output, qc, file = snakemake@output$rdata)
invisible(file.remove(prep[file.exists(prep)]))

## evidence segments
# Segments follow aspcf's breakpoints (wherever segmented logR or segmented BAF changes)
m <- s$mask
pos <- ascat.bc$SNPpos
chr <- as.character(pos[, 1])
loc <- pos[, 2]
logr <- ascat.bc$Tumor_LogR[, 1]
baf <- abs(ascat.bc$Tumor_BAF[, 1] - 0.5) + 0.5            # mirrored, so both alleles read the same way
het_seg <- ascat.bc$Tumor_BAF_segmented[[1]]                # segmented BAF at the germline hets only
het <- rownames(pos) %in% rownames(het_seg)

# Segment ids: a new segment starts at each chromosome, and wherever segmented logR or segmented BAF changes
# (segmented BAF is carried over the non-het loci between hets)
baf_seg <- rep(NA_real_, length(chr))
baf_seg[match(rownames(het_seg), rownames(pos))] <- het_seg[, 1]
baf_seg <- ave(baf_seg, chr, FUN = function(v) if (all(is.na(v))) v else nafill(nafill(v, "locf"), "nocb"))
key <- paste(chr, ascat.bc$Tumor_LogR_segmented[, 1], baf_seg)
id <- cumsum(c(TRUE, key[-1] != key[-length(key)]))

# Depth at each locus (column 7 of alleleCounter output is Good_depth), and the mean mirrored BAF a true het at
# that depth shows from sampling noise alone: 0.5 + E|k/d - 0.5| with k ~ Binomial(d, 0.5).
cnt <- rbindlist(lapply(snakemake@input$tumour, fread, select = c(1, 2, 7), col.names = c("chr", "pos", "depth")))
median_depth <- median(cnt$depth)
depth <- cnt$depth[match(rownames(pos), paste(sub("^chr", "", cnt$chr), cnt$pos, sep = "_"))]
noise_baf <- function(d) vapply(d, function(n) { k <- 0:n; 0.5 + sum(dbinom(k, n, 0.5) * abs(k / n - 0.5)) }, 0)
depths <- sort(unique(depth[het & !is.na(depth) & depth > 0]))
expected <- noise_baf(depths)[match(depth, depths)]

# One row per segment
seg <- data.table(id, chr, loc, logr, baf, het, expected)[, .(
    chr = chr[1], start = min(loc) - 1, end = max(loc), n_loci = .N, n_het_loci = sum(het),
    mean_logr = mean(logr, na.rm = TRUE),
    mean_baf = if (any(het)) mean(baf[het], na.rm = TRUE) else NA_real_,
    expected_baf = if (any(het)) mean(expected[het], na.rm = TRUE) else NA_real_), by = id]
baseline_logr <- ifelse(seg$chr == "X" & gender == "XY", median(logr[chr == "X"], na.rm = TRUE),
                        median(logr[chr != "X"], na.rm = TRUE))
seg[, logr_shift := mean_logr - baseline_logr]
seg[, baf_excess := mean_baf - expected_baf]

# Evidence and flag
baf_used <- median_depth >= m$min_depth
big <- seg$n_loci >= m$min_loci & seg$end - seg$start >= m$min_size
ev_logr <- big & abs(seg$logr_shift) >= m$min_abs_logr
ev_baf <- big & baf_used & seg$n_het_loci >= m$min_het_loci & !is.na(seg$baf_excess) & seg$baf_excess >= m$baf_margin
seg[, evidence := fifelse(ev_logr & ev_baf, "logr+baf", fifelse(ev_logr, "logr", fifelse(ev_baf, "baf", "none")))]
seg[, flag := evidence != "none"]

## ASCAT copy number, when the fit worked: the ASCAT segment containing each segment's midpoint, and its state
# relative to the clone's rounded ploidy: gain, loss, cnloh, imbalance, (unequal alleles at baseline copy number,
# ploidy >= 3 only) or neutral
fit_ok <- !(sample %in% ascat.output$failedarrays) && NROW(ascat.output$segments) > 0
a <- if (fit_ok) ascat.output$segments else data.frame(chr = character(), startpos = numeric(), endpos = numeric(),
                                                       nMajor = integer(), nMinor = integer())
mid <- (seg$start + 1 + seg$end) / 2
hit <- vapply(seq_len(nrow(seg)), function(j)
    which(a$chr == seg$chr[j] & a$startpos <= mid[j] & a$endpos >= mid[j])[1], 0L)
nMajor <- a$nMajor[hit]
nMinor <- a$nMinor[hit]
ploidy <- if (fit_ok) round(ascat.output$ploidy[[sample]]) else NA
expected_cn <- ifelse(seg$chr == "X" & gender == "XY", ploidy / 2, ploidy)
total <- nMajor + nMinor
state <- ifelse(total > expected_cn, "gain",
         ifelse(total < expected_cn, "loss",
         ifelse(nMinor == 0 & expected_cn >= 2, "cnloh",
         ifelse(nMajor != nMinor & expected_cn >= 2, "imbalance", "neutral"))))

# BED-like (0-based start), chr-prefixed like the VCFs
segments <- data.frame(
    chrom = sprintf("chr%s", seg$chr),
    start = seg$start,
    end = seg$end,
    sample = sample,
    n_loci = seg$n_loci,
    n_het_loci = seg$n_het_loci,
    mean_logr = round(seg$mean_logr, 4),
    logr_shift = round(seg$logr_shift, 4),
    mean_baf = round(seg$mean_baf, 4),
    expected_baf = round(seg$expected_baf, 4),
    baf_excess = round(seg$baf_excess, 4),
    evidence = seg$evidence,
    flag = seg$flag,
    nMajor = nMajor,
    nMinor = nMinor,
    total_cn = total,
    ascat_state = state,
    purity = if (fit_ok) round(ascat.output$purity[[sample]], 4) else NA,
    ploidy = if (fit_ok) round(ascat.output$ploidy[[sample]], 4) else NA,
    mode = s$mode
)
fwrite(segments, snakemake@output$segments, sep = "\t", na = "NA", quote = FALSE, scipen = 50)

## per-clone metrics
qc <- cbind(sample = sample, mode = s$mode, normal = if (matched) paste(unlist(s$normal_samples), collapse = ",") else NA,
            median_depth = median_depth, baf_used = baf_used, fit_ok = fit_ok,
            nonaberrant = sample %in% ascat.output$nonaberrantarrays,
            n_segments = nrow(segments), n_flagged = sum(segments$flag),
            flagged_mb = round(sum((segments$end - segments$start)[segments$flag]) / 1e6, 2),
            qc[, setdiff(colnames(qc), "sample"), drop = FALSE])
fwrite(qc, snakemake@output$metrics, sep = "\t", na = "NA", quote = FALSE, scipen = 50)

# Log notes: low depth (tumour-only germline prediction is tuned for >= 50x) and failed fits
message(sprintf("%s: median depth %.0f; %d of %d segments flagged", sample, median_depth, sum(segments$flag), nrow(segments)))
if (!baf_used) message(sprintf("WARNING %s: median depth below %d, so segments are flagged on logR only", sample, m$min_depth))
if (!matched && median_depth < 30) message(sprintf("WARNING %s: the %s preset is tuned for >= 50x", sample, s$platform))
if (!fit_ok) message(sprintf("WARNING %s: ASCAT found no purity/ploidy fit; flags use the aspcf segments only", sample))
