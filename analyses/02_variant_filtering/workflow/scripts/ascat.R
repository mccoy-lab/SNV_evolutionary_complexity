# ASCAT fit for one clone, following the ASCAT v3 HTS workflow:
#   prepareHTS -> loadData -> correctLogR (GC, RT) -> [predictGermlineGenotypes] -> aspcf -> runAscat -> metrics
# mode = matched:   logR/BAF relative to the donor's ASCAT normal (one library, or several pooled by the
#                   ascat_pooled_normal rule); germline hets come from the normal's BAF
# mode = unmatched: ASCAT tumour-only mode (no normal BAM); germline hets predicted with ascat.predictGermlineGenotypes
# Allele counts come from the ascat_allele_counts rule, so prepareHTS skips alleleCounter.
#
# segments: one row per ASCAT segment, BED-like (0-based start, chr-prefixed); state is relative to the clone's
#   rounded ploidy (half of it on chrX in males): gain, loss, cnloh (all copies from one allele), imbalance
#   (unequal alleles at baseline copy number, ploidy >= 3 only) or neutral; flag = state != neutral
# metrics:  ascat.metrics plus mode, normal, median locus depth, fit_ok and nonaberrant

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

## segments, annotated with loci counts, mean corrected logR, mirrored BAF at germline hets, and state
fit_ok <- !(sample %in% ascat.output$failedarrays) && !is.null(ascat.output$segments)
seg <- if (fit_ok) ascat.output$segments else
    data.frame(sample = character(), 
               chr = character(), 
               startpos = integer(), 
               endpos = integer(), 
               nMajor = integer(), 
               nMinor = integer()
               )
# Per-locus values: position, corrected logR, whether the locus is a germline het (the loci aspcf segmented
# BAF at), and BAF mirrored around 0.5 so both alleles read the same way. in_seg: the loci inside each segment
pos <- ascat.bc$SNPpos
logr <- ascat.bc$Tumor_LogR[, 1]
hets <- rownames(ascat.bc$Tumor_BAF_segmented[[1]])
het <- rownames(pos) %in% hets
baf <- abs(ascat.bc$Tumor_BAF[, 1] - 0.5) + 0.5
in_seg <- lapply(seq_len(nrow(seg)), function(i)
    which(pos[, 1] == seg$chr[i] & pos[, 2] >= seg$startpos[i] & pos[, 2] <= seg$endpos[i]))

# State against the expected copy number
ploidy <- if (fit_ok) round(ascat.output$ploidy[[sample]]) else NA
baseline <- ifelse(seg$chr == "X" & gender == "XY", ploidy / 2, ploidy)
total <- seg$nMajor + seg$nMinor
state <- ifelse(total > baseline, "gain",
         ifelse(total < baseline, "loss",
         ifelse(seg$nMinor == 0 & baseline >= 2, "cnloh",
         ifelse(seg$nMajor != seg$nMinor & baseline >= 2, "imbalance", "neutral"))))

# One row per segment. ASCAT's startpos/endpos are the first and last loci (1-based).
# chromosomes get the chr prefix used by the VCFs
segments <- data.frame(
    chrom = sprintf("chr%s", seg$chr), 
    start = seg$startpos - 1, 
    end = seg$endpos, 
    sample = rep(sample, nrow(seg)),
    nMajor = seg$nMajor, 
    nMinor = seg$nMinor, 
    total_cn = total, 
    state = state, 
    flag = state != "neutral",
    n_loci = vapply(in_seg, length, 0L),
    n_het_loci = vapply(in_seg, function(j) sum(het[j]), 0L),
    mean_logr = round(vapply(in_seg, function(j) mean(logr[j], na.rm = TRUE), 0), 4),
    mean_baf = round(vapply(in_seg, function(j) if (any(het[j])) mean(baf[j][het[j]], na.rm = TRUE) else NA_real_, 0), 4),
    purity = rep(if (fit_ok) round(ascat.output$purity[[sample]], 4) else NA, nrow(seg)),
    ploidy = rep(if (fit_ok) round(ascat.output$ploidy[[sample]], 4) else NA, nrow(seg)),
    mode = rep(s$mode, nrow(seg))
)
fwrite(segments, snakemake@output$segments, sep = "\t", na = "NA", quote = FALSE, scipen = 50)

## per-clone metrics; median depth over all counted loci (column 7 of alleleCounter output is Good_depth)
# ascat.metrics columns follow the pipeline's own: mode, the normal libraries used (comma-separated if pooled),
# median depth, whether the fit succeeded, and whether ASCAT found the clone non-aberrant
depth <- unlist(lapply(snakemake@input$tumour, function(f) fread(f, select = 7)[[1]]))
qc <- cbind(sample = sample, mode = s$mode, normal = if (matched) paste(unlist(s$normal_samples), collapse = ",") else NA,
            median_depth = median(depth), fit_ok = fit_ok,
            nonaberrant = sample %in% ascat.output$nonaberrantarrays,
            qc[, setdiff(colnames(qc), "sample"), drop = FALSE])
fwrite(qc, snakemake@output$metrics, sep = "\t", na = "NA", quote = FALSE, scipen = 50)
# Low depth weakens tumour-only germline prediction, so unmatched clones below 30x get a warning in the log
if (matched || median(depth) >= 30) {
    message(sprintf("%s: median depth %.0f", sample, median(depth)))
} else {
    message(sprintf("WARNING %s: median depth %.0f; the %s preset is tuned for >= 50x", sample, median(depth), s$platform))
}
