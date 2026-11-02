# Posterior probability of a CNV for each segment of each clone.
#
# Segments: the union of CBS (DNAcopy) breakpoints across the three signals (cnv_segment.R), per clone, then
# refined with the likelihood itself: within each segment the best split is accepted when its 
# log-likelihood gain exceeds split_penalty * log(sites in segment) per added breakpoint (BIC-style), recursively.
#
# States k: normal (2 copies), gain (3), loss (1), copy-neutral LOH (2), each non-normal state at
# every cell fraction f in model.cell_fractions (mosaic events). For a state with c copies, b of them
# carrying the B allele, the expected het VAF and depth ratio are
#   p = ((1 - f) + f b) / (2 (1 - f) + f c)        d = (2 (1 - f) + f c) / 2
#
# Log-likelihood of a segment S under (k, f):
#   allelic  sum over sites of log[ 1/2 BB(alt | n, q(p), rho) + 1/2 BB(alt | n, q(1 - p), rho) ]
#            (phase unknown, so either haplotype may carry the event); q() applies the reference
#            bias fitted at normal het sites and keeps VAFs within [error_rate, 1 - error_rate]
#   depth    sum over bins of log NB(depth | expected_depth * d, size)
# The allelic term is conditional on site depth, so the two terms combine without double counting,
# and every site adds its own log-likelihood: evidence scales with the number of sites and their depth.
# f is integrated out with a uniform weight; state priors are estimated by EM across all segments of
# all clones in the donor; P(CNV) = 1 - P(normal). Segments with P(CNV) >= min_posterior are masked.
# rho, the normal het VAF and the NB size are fitted from bins flagged allelic_normal by cnv_bins.py.

log <- file(snakemake@log[[1]], open = "wt")
sink(log, type = "message")
sink(log, type = "output")

suppressPackageStartupMessages(library(data.table))

cnv <- snakemake@params[["cnv"]]
model <- cnv[["model"]]
contigs <- unlist(snakemake@params[["contigs"]])
overrides <- snakemake@params[["overrides"]]
eps <- model[["error_rate"]]
fractions <- unlist(model[["cell_fractions"]])

# fread's own .gz support needs R.utils; decompress through a pipe instead
read_gz <- function(path) fread(cmd = sprintf("gzip -cd '%s'", path))
bins <- read_gz(snakemake@input[["bins"]])
sites <- read_gz(snakemake@input[["sites"]])
segs <- fread(snakemake@input[["segments"]])
samples <- unique(bins$sample)
# one row per bin; bins are numbered 0..n-1 genome-wide, so row = bin + 1 throughout
bin_info <- unique(bins[, .(chrom, bin, start, end, n_sites)])[order(bin)]
stopifnot(identical(bin_info$bin, seq_len(nrow(bin_info)) - 1L))
n_bins <- nrow(bin_info)
setkey(bins, sample, bin)  # bins[.(clone)] returns that clone's bins in bin order

# log(exp(x) + exp(y)) and per-row log-sum-exp of a matrix
logsumexp2 <- function(x, y) { m <- pmax(x, y); m + log(exp(x - m) + exp(y - m)) }
logsumexp_rows <- function(m) { mx <- apply(m, 1, max); mx + log(rowSums(exp(m - mx))) }
# beta-binomial log pmf of a alt reads in n, parameterised by mean mu and overdispersion rho
lbb <- function(a, n, mu, rho) {
    al <- mu * (1 - rho) / rho
    be <- (1 - mu) * (1 - rho) / rho
    lchoose(n, a) + lbeta(a + al, n - a + be) - lbeta(al, be)
}

## -- states -- ##
# b = copies of the altered haplotype, c = total copies, in the cells carrying the event
states <- data.table(state = c("normal", "gain", "loss", "cnloh"), b = c(1, 2, 1, 2), c = c(2, 3, 1, 2))
# every (state, cell fraction) pair; normal has a single entry at f = 0. Columns of all likelihood
# matrices below follow the rows of combos.
combos <- rbind(data.table(state = "normal", f = 0),
                CJ(state = c("gain", "loss", "cnloh"), f = fractions))
combos <- merge(combos, states, by = "state", sort = FALSE)
combos[, p := ((1 - f) + f * b) / (2 * (1 - f) + f * c)]  # expected VAF of the altered haplotype's allele
combos[, d := (2 * (1 - f) + f * c) / 2]                  # expected depth relative to copy-normal
state_names <- states$state

## -- allelic model: fit normal het VAF and overdispersion at allelically normal bins -- ##
# per-site total depth, alt reads and bin for clone j
counts <- function(j) {
    data.table(n = sites[[paste0(j, "_ref")]] + sites[[paste0(j, "_alt")]],
               a = sites[[paste0(j, "_alt")]], bin = sites$bin)
}
# pooled (n, a) frequency table over covered sites in allelically normal bins of all clones,
# so the fit below runs over unique pairs instead of every site
normal_tab <- rbindlist(lapply(samples, function(j) {
    x <- counts(j)
    x[n > 0 & bin %in% bins[.(j)][allelic_normal == 1, bin], .N, by = .(n, a)]
}))[, .(N = sum(N)), by = .(n, a)]
# bounded so near-binomial data (rho -> 0) cannot push lbeta() past double precision
fit <- optim(c(0.5, log(0.01)), function(par)
    -sum(normal_tab$N * lbb(normal_tab$a, normal_tab$n, par[1], exp(par[2]))),
    method = "L-BFGS-B", lower = c(0.3, log(1e-6)), upper = c(0.7, log(0.5)))
beta0 <- fit$par[1]  # mean VAF at normal hets; < 0.5 reflects reference mapping bias
rho <- exp(fit$par[2])
# q(): map a true allele fraction x to the expected observed VAF, scaling alt reads by the odds
# w fitted at normal hets (q(0.5) = beta0), then clamp to [eps, 1 - eps] for errors and LOH
w <- beta0 / (1 - beta0)
q <- function(x) pmin(pmax(x * w / (x * w + 1 - x), eps), 1 - eps)
message(sprintf("normal het VAF %.4f, beta-binomial rho %.5f", beta0, rho))

# log-likelihood table over the (n, alt) pairs present in the data
# (row = unique pair, looked up by key = n * K + a; column = row of combos)
all_na <- unique(rbindlist(lapply(samples, function(j) unique(counts(j)[, .(n, a)]))))
K <- max(all_na$n) + 1
all_na[, key := n * K + a]
ll_tab <- sapply(seq_len(nrow(combos)), function(i) {
    p <- combos$p[i]
    if (combos$state[i] == "normal") lbb(all_na$a, all_na$n, q(p), rho)
    # phase unknown: the altered haplotype carries the alt allele or the ref allele with equal probability
    else logsumexp2(lbb(all_na$a, all_na$n, q(p), rho), lbb(all_na$a, all_na$n, q(1 - p), rho)) + log(0.5)
})

## -- depth model: negative binomial size from allelically normal bins -- ##
# NB variance mu + mu^2 / size, so Var(depth / mu - 1) = 1 / mu + 1 / size; estimate the total with
# a robust MAD, subtract the Poisson part 1 / mu, and floor at 1e-6 (size <= 1e6)
nb <- bins[allelic_normal == 1 & expected_depth > 0]
inv_size <- max(mad(nb$depth / nb$expected_depth - 1)^2 - median(1 / nb$expected_depth), 1e-6)
nb_size <- 1 / inv_size
message(sprintf("depth NB size %.1f (CV beyond Poisson %.3f)", nb_size, sqrt(inv_size)))

## -- likelihood-based refinement of CBS segments -- ##
# cs: cumulative per-bin log-likelihoods (row b + 1 = sum over bins < b), one column per state/fraction
# elementwise max across the columns of a matrix (one value per row)
row_max <- function(m) do.call(pmax, lapply(seq_len(ncol(m)), function(k) m[, k]))
# log-likelihood of bins a..b under their single best (state, f); 0 for an empty range
best_single <- function(cs, a, b) if (b < a) 0 else max(cs[b + 2, ] - cs[a + 1, ])
sites_cum <- c(0, cumsum(bin_info$n_sites))  # sites in bins s..e = sites_cum[e + 2] - sites_cum[s + 1]
# split bins s..e into left (s..i-1), inner (i..j) and right (j+1..e), each taking its best (state, f),
# when that beats a single (state, f) by more than the penalty per added breakpoint; recurse into
# the pieces. Returns a list of c(start_bin, end_bin).
refine <- function(cs, s, e) {
    if (e <= s) return(list(c(s, e)))
    idx <- s:e
    penalty <- model[["split_penalty"]] * log(sites_cum[e + 2] - sites_cum[s + 1])
    base <- best_single(cs, s, e)
    # best fit of every possible left and right flank, computed once
    left <- vapply(idx, function(i) best_single(cs, s, i - 1), numeric(1))
    right <- vapply(idx, function(j) best_single(cs, j + 1, e), numeric(1))
    best <- list(gain = 0)
    for (ii in seq_along(idx)) {
        i <- idx[ii]
        js <- idx[ii:length(idx)]
        # best inner fit for every end j >= i at once
        inner <- row_max(cs[js + 2, , drop = FALSE] - matrix(cs[i + 1, ], length(js), ncol(cs), byrow = TRUE))
        # a breakpoint is added only where a flank is non-empty
        gain <- left[ii] + inner + right[ii:length(idx)] - base - ((i > s) + (js < e)) * penalty
        k <- which.max(gain)
        if (gain[k] > best$gain) best <- list(gain = gain[k], i = i, j = js[k])
    }
    if (best$gain <= 0) return(list(c(s, e)))
    pieces <- list(c(best$i, best$j))
    if (best$i > s) pieces <- c(pieces, list(c(s, best$i - 1)))
    if (best$j < e) pieces <- c(pieces, list(c(best$j + 1, e)))
    do.call(c, lapply(pieces, function(p) refine(cs, p[1], p[2])))
}

## -- per-clone bin log-likelihoods and segment fragments -- ##
frag_list <- list()
frag_ll <- list()
for (j in samples) {
    x <- counts(j)
    # per-site log-likelihoods by table lookup, summed into bins (rows = bins in order, all bins
    # present because every bin has sites)
    site_ll <- ll_tab[match(x$n * K + x$a, all_na$key), , drop = FALSE]
    allelic <- rowsum(site_ll, x$bin, reorder = TRUE)
    bj <- bins[.(j)]
    # per-bin depth term; mu floored so bins with zero expected depth stay finite
    depth_ll <- sapply(combos$d, function(d)
        dnbinom(bj$depth, size = nb_size, mu = pmax(bj$expected_depth * d, 1e-3), log = TRUE))
    # cumulative sums over bins: the log-likelihood of any bin range is a difference of two rows
    cs <- rbind(0, apply(allelic + depth_ll, 2, cumsum))

    # starting segments: every CBS start in any signal for this clone, plus each chromosome start
    sj <- segs[sample == j]
    for (ch in unique(bin_info$chrom)) {
        cb <- bin_info[chrom == ch, bin]
        bp <- sort(unique(c(min(cb), sj[chrom == ch, start_bin])))
        ends <- c(bp[-1] - 1, max(cb))
        pieces <- do.call(rbind, do.call(c, lapply(seq_along(bp), function(i) refine(cs, bp[i], ends[i]))))
        pieces <- pieces[order(pieces[, 1]), , drop = FALSE]
        frag_list[[length(frag_list) + 1]] <- data.table(sample = j, chrom = ch, start_bin = pieces[, 1],
                                                         end_bin = pieces[, 2])
        # fragment log-likelihood under every (state, f)
        frag_ll[[length(frag_ll) + 1]] <- cs[pieces[, 2] + 2, , drop = FALSE] - cs[pieces[, 1] + 1, , drop = FALSE]
    }
}
frags <- rbindlist(frag_list)
Lf <- do.call(rbind, frag_ll)  # fragments x combos, rows aligned with frags
frags[, `:=`(start = bin_info$start[start_bin + 1], end = bin_info$end[end_bin + 1],
             n_bins = end_bin - start_bin + 1L)]
frags[, n_sites := mapply(function(s, e) sum(bin_info$n_sites[(s:e) + 1]), start_bin, end_bin)]

# marginal log-likelihood per state, cell fraction integrated out with uniform weight
Ls <- sapply(state_names, function(k) {
    cols <- which(combos$state == k)
    if (length(cols) == 1) Lf[, cols] else logsumexp_rows(Lf[, cols, drop = FALSE]) - log(length(cols))
})

## -- EM for state priors -- ##
# mixture over fragments: E-step = posterior state per fragment given the priors, M-step = priors set
# to the mean posterior, with a Dirichlet pseudocount so no state's prior reaches 0
prior <- setNames(c(0.97, rep(0.01, 3)), state_names)
pseudo <- model[["prior_pseudocount"]]
for (iter in seq_len(model[["em_max_iter"]])) {
    lp <- sweep(Ls, 2, log(prior), "+")
    post <- exp(lp - apply(lp, 1, max))  # subtract the row max before exp to avoid underflow
    post <- post / rowSums(post)
    new_prior <- (colSums(post) + pseudo) / (nrow(post) + pseudo * length(prior))
    delta <- max(abs(new_prior - prior))
    prior <- new_prior
    if (delta < model[["em_tol"]]) break
}
message(sprintf("EM: %d iterations, priors %s", iter, paste(sprintf("%s=%.4g", names(prior), prior), collapse = ", ")))
# final posteriors under the converged priors
lp <- sweep(Ls, 2, log(prior), "+")
post <- exp(lp - apply(lp, 1, max))
post <- post / rowSums(post)

frags[, p_cnv := 1 - post[, "normal"]]
frags[, map_state := state_names[max.col(post, ties.method = "first")]]
# most likely cell fraction within the MAP state (reported only; f is integrated out for the posterior)
frags[, map_f := mapply(function(i, k) if (k == "normal") NA_real_ else
    combos$f[combos$state == k][which.max(Lf[i, combos$state == k])], seq_len(.N), map_state)]
frags[, masked := p_cnv >= model[["min_posterior"]]]
for (k in state_names) {
    frags[, paste0("loglik_", k) := round(Ls[, k], 2)]
    frags[, paste0("post_", k) := signif(post[, k], 4)]
}

## -- masks -- ##
# "chr:start-end" strings (1-based, inclusive) -> 0-based half-open intervals
parse_regions <- function(x) {
    if (length(x) == 0) return(data.table(chrom = character(), start = numeric(), end = numeric()))
    m <- regmatches(unlist(x), regexec("^([^:]+):([0-9]+)-([0-9]+)$", unlist(x)))
    bad <- lengths(m) != 4
    if (any(bad)) stop("Bad override region(s), expected chr:start-end: ", paste(unlist(x)[bad], collapse = ", "))
    data.table(chrom = sapply(m, `[`, 2), start = as.numeric(sapply(m, `[`, 3)) - 1,
               end = as.numeric(sapply(m, `[`, 4)))
}
# merge overlapping or touching intervals per chromosome, keeping the distinct reasons
merge_intervals <- function(df) {
    if (nrow(df) == 0) return(df)
    df <- df[order(match(chrom, contigs), start)]
    # a new group starts when an interval begins after every earlier interval has ended
    df[, grp := cumsum(c(TRUE, start[-1] > cummax(end)[-.N])), by = chrom]
    df[, .(start = min(start), end = max(end), reason = paste(unique(unlist(strsplit(reason, ","))), collapse = ",")),
       by = .(grp, chrom)][, grp := NULL][]
}

# per clone: padded masked fragments, minus any that overlap a manual "drop", plus manual "add" regions
masks <- list()
for (j in samples) {
    m <- frags[sample == j & masked == TRUE,
               .(chrom, start = pmax(0, start - cnv[["pad_bp"]]), end = end + cnv[["pad_bp"]],
                 reason = sprintf("%s:f=%s", map_state, map_f))]
    o <- overrides[[j]]
    drop <- parse_regions(o[["drop"]])
    # drop removes whole masked fragments that touch the region, not just the overlap
    if (nrow(m) > 0 && nrow(drop) > 0) {
        hit <- sapply(seq_len(nrow(m)), function(i)
            any(drop$chrom == m$chrom[i] & drop$start < m$end[i] & drop$end > m$start[i]))
        m <- m[!hit]
    }
    add <- parse_regions(o[["add"]])
    if (nrow(add) > 0) m <- rbind(m, add[, reason := "manual"])
    m <- merge_intervals(m)
    if (nrow(m) > 0) masks[[length(masks) + 1]] <- m[, .(chrom, start, end, sample = j, reason)]
}
unknown <- setdiff(names(overrides), samples)
if (length(unknown)) message("Overrides for clones not in the QC-passing set: ", paste(unknown, collapse = ", "))
mask_df <- if (length(masks)) rbindlist(masks) else
    data.table(chrom = character(), start = numeric(), end = numeric(), sample = character(), reason = character())
# BED (chrom, start, end, clone, reason), no header; coordinates as plain integers, never scientific notation
fwrite(mask_df[, .(chrom, start = format(start, scientific = FALSE, trim = TRUE),
                   end = format(end, scientific = FALSE, trim = TRUE), sample, reason)],
       snakemake@output[["bed"]], sep = "\t", col.names = FALSE, quote = FALSE)

# per-fragment results, then fitted model parameters
fwrite(frags[, c("sample", "chrom", "start", "end", "start_bin", "end_bin", "n_bins", "n_sites", "p_cnv",
                 "map_state", "map_f", "masked", paste0("post_", state_names), paste0("loglik_", state_names)),
             with = FALSE][, p_cnv := signif(p_cnv, 4)],
       snakemake@output[["posterior"]], sep = "\t", quote = FALSE)
fwrite(data.table(parameter = c("normal_het_vaf", "allelic_rho", "depth_nb_size", "em_iterations",
                                paste0("prior_", names(prior)), "n_segments", "n_masked_segments"),
                  value = c(signif(beta0, 5), signif(rho, 5), signif(nb_size, 5), iter, signif(prior, 5),
                            nrow(frags), sum(frags$masked))),
       snakemake@output[["model"]], sep = "\t", quote = FALSE)

## -- plots: one page per clone -- ##
# concatenated genome axis: chromosome length = last panel site; gpos() maps (chrom, bp) onto it
chrom_len <- bin_info[, .(len = max(end)), by = chrom]
chrom_len <- chrom_len[order(match(chrom, contigs))]
offset <- setNames(c(0, cumsum(as.numeric(chrom_len$len)))[seq_len(nrow(chrom_len))], chrom_len$chrom)
gpos <- function(chrom, x) offset[chrom] + x
# fixed y ranges; points outside are drawn at the edge
ylims <- list(logr = c(-1.5, 1.5), mbaf_excess = c(-0.2, 0.5), het_loss = c(0, 1))
state_col <- c(normal = "grey50", gain = "firebrick", loss = "royalblue", cnloh = "darkorange")

pdf(snakemake@output[["pdf"]], width = 14, height = 10)
for (j in samples) {
    d <- bins[.(j)]
    sm <- mask_df[sample == j]
    fj <- frags[sample == j]
    # panels: logr, mbaf_excess, het_loss (bins as points, CBS segment means in red), then P(CNV)
    par(mfrow = c(4, 1), mar = c(2, 4, 1.5, 1), oma = c(1, 0, 2, 0))
    # shade this clone's final (padded) mask regions
    shade <- function(lo, hi) if (nrow(sm) > 0)
        rect(gpos(sm$chrom, sm$start), lo, gpos(sm$chrom, sm$end), hi, col = adjustcolor("orange", 0.25), border = NA)
    for (sig in names(ylims)) {
        plot(gpos(d$chrom, (d$start + d$end) / 2), pmin(pmax(d[[sig]], ylims[[sig]][1]), ylims[[sig]][2]),
             pch = 16, cex = 0.3, col = "grey40", ylim = ylims[[sig]], xaxt = "n", xlab = "", ylab = sig, xaxs = "i")
        shade(ylims[[sig]][1], ylims[[sig]][2])
        ss <- segs[sample == j & signal == sig]
        if (nrow(ss) > 0) segments(gpos(ss$chrom, ss$start), ss$seg_mean, gpos(ss$chrom, ss$end), ss$seg_mean,
                                   col = "red", lwd = 2)
        abline(v = offset[-1], col = "grey80")
        axis(1, at = offset + chrom_len$len / 2, labels = sub("^chr", "", chrom_len$chrom), tick = FALSE, cex.axis = 0.7)
    }
    plot(NA, xlim = c(0, sum(as.numeric(chrom_len$len))), ylim = c(0, 1), xaxt = "n", xlab = "",
         ylab = "P(CNV)", xaxs = "i")
    shade(0, 1)
    # one line per fragment at its P(CNV), coloured by MAP state when P(CNV) >= 0.5; dashed = min_posterior
    segments(gpos(fj$chrom, fj$start), fj$p_cnv, gpos(fj$chrom, fj$end), fj$p_cnv,
             col = state_col[ifelse(fj$p_cnv >= 0.5, fj$map_state, "normal")], lwd = 3)
    abline(h = model[["min_posterior"]], lty = 2, col = "steelblue")
    abline(v = offset[-1], col = "grey80")
    axis(1, at = offset + chrom_len$len / 2, labels = sub("^chr", "", chrom_len$chrom), tick = FALSE, cex.axis = 0.7)
    legend("topright", legend = names(state_col)[-1], col = state_col[-1], lwd = 3, horiz = TRUE, bty = "n", cex = 0.8)
    mtext(sprintf("%s  (%d masked regions)", j, nrow(sm)), outer = TRUE, cex = 1.1)
}
invisible(dev.off())
