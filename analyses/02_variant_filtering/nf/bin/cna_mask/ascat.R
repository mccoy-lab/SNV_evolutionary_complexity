# ASCAT fit for one clone, following the ASCAT v3 HTS workflow:
#   prepareHTS -> loadData -> correctLogR (GC, RT) -> [predictGermlineGenotypes] -> aspcf -> runAscat -> metrics
# mode = matched:   logR/BAF relative to the donor's ASCAT normal (one library, or several pooled by the
#                   ASCAT_POOLED_NORMAL process); germline hets come from the normal's BAF
# mode = unmatched: ASCAT tumour-only mode (no normal BAM); germline hets predicted with ascat.predictGermlineGenotypes
# Allele counts come from the ASCAT_ALLELE_COUNTS process, so prepareHTS skips alleleCounter.
#
# segments: one row per ASCAT copy-number segment, BED-like (0-based start, chr-prefixed), with nMajor/nMinor, its
#   state relative to the clone's ploidy, and altered = not neutral; no rows when ASCAT found no fit
# metrics:  ascat.metrics plus mode, normal, median locus depth, fit_ok, nonaberrant and altered totals

## setup: command line
# Rscript ascat.R --sample S --gender XX|XY --settings '<json>' --tumour-bam P [--normal-bam P1,P2] --counts-dir D
#   --alleles-prefix P --loci-prefix P --gc F --rt F --outdir D --segments F --metrics F --rdata F
# R output and messages (ASCAT prints progress with both) go to stdout/stderr, which Nextflow keeps in the task log
suppressPackageStartupMessages({ library(ASCAT); library(data.table); library(jsonlite) })
argv <- commandArgs(trailingOnly = TRUE)
arg <- function(name, default = NULL) {
  i <- match(paste0("--", name), argv)
  if (is.na(i)) default else argv[i + 1]
}

## inputs from the rule
# settings: ascat parameters with the donor's overrides (mode, normal, normal_samples), as JSON
# normal:   name prepareHTS uses to find the normal's counts (a library, or <donor>_pooled_normal); NA if unmatched
# prep:     tumour/normal logR and BAF files that prepareHTS writes and loadData reads, kept in the clone's output dir
s <- fromJSON(arg("settings"), simplifyVector = FALSE)
sample <- arg("sample")
matched <- s$mode == "matched"
normal <- if (matched) s$normal else NA
gender <- arg("gender")
out_dir <- normalizePath(arg("outdir"))
counts_dir <- arg("counts-dir", ".")
prep <- file.path(out_dir, paste0(sample, c("_tumourLogR.txt", "_tumourBAF.txt", "_normalLogR.txt", "_normalBAF.txt")))
abs_prefix <- function(p) file.path(normalizePath(dirname(p)), basename(p))  # prefixes are not files
alleles_prefix <- abs_prefix(arg("alleles-prefix"))
loci_prefix <- abs_prefix(arg("loci-prefix"))

## logR and BAF; prepareHTS reads <name>_alleleFrequencies_chr<CHR>.txt from the working directory
wd <- setwd(counts_dir)
ascat.prepareHTS(
    tumourseqfile = arg("tumour-bam"),
    normalseqfile = if (matched) arg("normal-bam") else NA,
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
ascat.bc <- ascat.correctLogR(ascat.bc, GCcontentfile = arg("gc"), replictimingfile = arg("rt"))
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
save(ascat.output, qc, file = arg("rdata"))
pcfed <- list.files(out_dir, pattern = "\\.PCFed\\.txt$", full.names = TRUE)
invisible(file.remove(c(prep[file.exists(prep)], pcfed)))

## ASCAT copy-number segments
# One row per ASCAT segment (runAscat's integer allele-specific copy number) when the fit worked, with its state
# relative to the clone's rounded ploidy: gain, loss, cnloh (one allele lost at baseline copy number), imbalance
# (unequal alleles at baseline copy number, ploidy >= 3 only) or neutral.
fit_ok <- !(sample %in% ascat.output$failedarrays) && NROW(ascat.output$segments) > 0
a <- if (fit_ok) as.data.table(ascat.output$segments) else
    data.table(chr = character(), startpos = numeric(), endpos = numeric(), nMajor = integer(), nMinor = integer())
a[, chr := as.character(chr)]
ploidy <- if (fit_ok) ascat.output$ploidy[[sample]] else NA_real_
purity <- if (fit_ok) ascat.output$purity[[sample]] else NA_real_
baseline <- ifelse(a$chr == "X" & gender == "XY", round(ploidy) / 2, round(ploidy))
a[, total_cn := nMajor + nMinor]
a[, state := fifelse(total_cn > baseline, "gain",
             fifelse(total_cn < baseline, "loss",
             fifelse(nMinor == 0 & baseline >= 2, "cnloh",
             fifelse(nMajor != nMinor & baseline >= 2, "imbalance", "neutral"))))]

# Loci in each segment, for QC: count, germline hets, mean logR and mean mirrored BAF at the hets
pos <- ascat.bc$SNPpos
het_seg <- ascat.bc$Tumor_BAF_segmented[[1]]
loci <- data.table(chr = as.character(pos[, 1]), loc = pos[, 2], logr = ascat.bc$Tumor_LogR[, 1],
                   baf = abs(ascat.bc$Tumor_BAF[, 1] - 0.5) + 0.5, het = rownames(pos) %in% rownames(het_seg))
per_seg <- loci[a, on = .(chr, loc >= startpos, loc <= endpos), .(
    n_loci = sum(!is.na(logr)), n_het_loci = sum(het, na.rm = TRUE),
    mean_logr = mean(logr, na.rm = TRUE),
    mean_baf = if (any(het, na.rm = TRUE)) mean(baf[het %in% TRUE], na.rm = TRUE) else NA_real_), by = .EACHI]

# BED-like (0-based start), chr-prefixed like the VCFs
segments <- data.frame(
    chrom = sprintf("chr%s", a$chr),
    start = a$startpos - 1,
    end = a$endpos,
    sample = rep(sample, nrow(a)),
    n_loci = per_seg$n_loci,
    n_het_loci = per_seg$n_het_loci,
    mean_logr = round(per_seg$mean_logr, 4),
    mean_baf = round(per_seg$mean_baf, 4),
    nMajor = a$nMajor,
    nMinor = a$nMinor,
    total_cn = a$total_cn,
    state = a$state,
    altered = a$state != "neutral",
    purity = rep(round(purity, 4), nrow(a)),
    ploidy = rep(round(ploidy, 4), nrow(a)),
    mode = rep(s$mode, nrow(a))
)
fwrite(segments, arg("segments"), sep = "\t", na = "NA", quote = FALSE, scipen = 50)

## per-clone metrics
# Median depth over the ASCAT loci (column 7 of alleleCounter output is Good_depth)
cnt <- rbindlist(lapply(list.files(counts_dir, pattern = paste0("^", sample, "_alleleFrequencies_chr.*\\.txt$"), full.names = TRUE), fread, select = 7, col.names = "depth"))
median_depth <- median(cnt$depth)
qc <- cbind(sample = sample, mode = s$mode, normal = if (matched) paste(unlist(s$normal_samples), collapse = ",") else NA,
            median_depth = median_depth, fit_ok = fit_ok,
            nonaberrant = sample %in% ascat.output$nonaberrantarrays,
            n_segments = nrow(segments), n_altered = sum(segments$altered),
            altered_mb = round(sum((segments$end - segments$start)[segments$altered]) / 1e6, 2),
            qc[, setdiff(colnames(qc), "sample"), drop = FALSE])
fwrite(qc, arg("metrics"), sep = "\t", na = "NA", quote = FALSE, scipen = 50)

# Log notes: low depth (tumour-only germline prediction is tuned for >= 50x) and failed fits
message(sprintf("%s: median depth %.0f; %d of %d ASCAT segments altered", sample, median_depth, sum(segments$altered), nrow(segments)))
if (!matched && median_depth < 30) message(sprintf("WARNING %s: the %s preset is tuned for >= 50x", sample, s$platform))
if (!fit_ok) message(sprintf("WARNING %s: ASCAT found no purity/ploidy fit; no copy number for this clone", sample))
