"""Bin germline het panel sites and compute per-clone CNV signals.

Bins hold bin_n_sites consecutive panel sites within a chromosome (a short trailing bin is merged
into the previous one). Output is a TSV with data stratified per clone and bin:
  logr         log2 of the clone's depth ratio (bin depth / clone median bin depth) over a per-bin
               reference.
  mbaf_excess  median |VAF - 0.5| at covered sites minus the clone's genome-wide median, so the
               binomial noise floor is removed.
  het_loss     fraction of covered sites showing only one allele; LOH ~ 1, normal ~ 0
  depth, expected_depth, allelic_normal
               bin read depth, its expectation if the bin were copy-normal (clone median bin depth x
               reference), and whether the bin was used for the reference; inputs to cnv_posterior.R
Covered = DP >= min_sample_dp. Allelic signals are NA when a bin has too few covered sites.

Also writes per-site ref/alt counts (columns <clone>_ref, <clone>_alt) with each site's bin, for the
site-level allelic likelihoods in cnv_posterior.R.
"""

import gzip
import sys

import numpy as np
import pandas as pd

sys.stderr = open(snakemake.log[0], "w")

cnv = snakemake.params.cnv
min_dp = snakemake.params.min_sample_dp
bin_n = cnv["bin_n_sites"]

# allelic signals need at least this many covered sites in a bin (never fewer than 10)
min_covered = max(10, int(cnv["min_bin_frac_covered"] * bin_n))

# panel allele depths for QC-passing clones only: ad[site, clone, (ref, alt)]
panel = np.load(snakemake.input.npz)
passed = [line.strip() for line in open(snakemake.input.passed) if line.strip()]
cols = [list(panel["samples"]).index(s) for s in passed]
ad = panel["ad"][:, cols, :].astype(np.float64)
chrom, pos = panel["chrom"], panel["pos"]

# per-site, per-clone allelic summaries; NaN where the clone is not covered at the site
ref, alt = ad[:, :, 0], ad[:, :, 1]
dp = ref + alt
covered = dp >= min_dp
with np.errstate(invalid="ignore", divide="ignore"):
    dev = np.where(covered, np.abs(alt / dp - 0.5), np.nan)  # mirrored BAF: 0 for a balanced het, 0.5 for LOH
one_allele = np.where(covered, (ref == 0) | (alt == 0), np.nan)  # het looks homozygous in this clone

# bin boundaries within each chromosome, in panel order
bins = []  # (chrom, first site index, one past last site index)
for c in dict.fromkeys(chrom):  # chromosomes in order of first appearance
    idx = np.flatnonzero(chrom == c)
    starts = list(range(0, len(idx), bin_n))
    # fold a trailing bin shorter than half a bin into the previous one
    if len(starts) > 1 and len(idx) - starts[-1] < bin_n / 2:
        starts.pop()
    ends = starts[1:] + [len(idx)]
    bins += [(c, idx[s], idx[e - 1] + 1) for s, e in zip(starts, ends)]
# bin index of every panel site, for the per-site output
site_bin = np.empty(len(chrom), dtype=np.int64)
for b, (_, lo, hi) in enumerate(bins):
    site_bin[lo:hi] = b

# per bin x clone: total depth always; allelic signals only when enough sites are covered
n_bins, n_clones = len(bins), len(passed)
depth = np.empty((n_bins, n_clones))
mbaf = np.full((n_bins, n_clones), np.nan)
het_loss = np.full((n_bins, n_clones), np.nan)
n_sites = np.empty(n_bins, dtype=int)
for b, (_, lo, hi) in enumerate(bins):
    n_sites[b] = hi - lo
    depth[b] = dp[lo:hi].sum(axis=0)
    ok = covered[lo:hi].sum(axis=0) >= min_covered
    with np.errstate(all="ignore"):
        mbaf[b, ok] = np.nanmedian(dev[lo:hi, ok], axis=0)
        het_loss[b, ok] = np.nanmean(one_allele[lo:hi, ok], axis=0)

# remove each clone's binomial noise floor (lower depth -> larger |VAF - 0.5| even at normal hets)
mbaf_excess = mbaf - np.nanmedian(mbaf, axis=0)

# depth reference per bin from allelically normal clones; all clones if too few are normal
ref_normal = cnv["reference_normal"]
normal = (mbaf_excess <= ref_normal["mirrored_baf_excess"]) & (het_loss <= ref_normal["het_loss_frac"])
ratio = depth / np.median(depth, axis=0)  # each clone's depth relative to its own median bin
reference = np.median(ratio, axis=1)  # fallback: median across all clones
n_normal = normal.sum(axis=1)
use = n_normal >= cnv["min_reference_clones"]
for b in np.flatnonzero(use):
    reference[b] = np.median(ratio[b, normal[b]])
print(f"{(~use).sum()} bins with < {cnv['min_reference_clones']} allelically normal clones use all clones as reference",
      file=sys.stderr)
# reference removes depth biases shared by all clones (GC, mappability, panel density)
with np.errstate(divide="ignore", invalid="ignore"):
    logr = np.log2(ratio / reference[:, None])
logr[~np.isfinite(logr)] = np.nan  # zero-depth bins
# read count expected in a copy-normal bin, used by the negative-binomial depth term in cnv_posterior.R
expected_depth = np.median(depth, axis=0)[None, :] * reference[:, None]

# one row per clone x bin; start is 0-based (BED-like), end is the last site's position
with gzip.open(snakemake.output.bins, "wt") as f:
    f.write("sample\tchrom\tbin\tstart\tend\tn_sites\tlogr\tmbaf_excess\thet_loss"
            "\tdepth\texpected_depth\tallelic_normal\n")
    for j, s in enumerate(passed):
        for b, (c, lo, hi) in enumerate(bins):
            f.write(
                f"{s}\t{c}\t{b}\t{pos[lo] - 1}\t{pos[hi - 1]}\t{n_sites[b]}"
                f"\t{logr[b, j]:.4f}\t{mbaf_excess[b, j]:.4f}\t{het_loss[b, j]:.4f}"
                f"\t{int(depth[b, j])}\t{expected_depth[b, j]:.2f}\t{int(normal[b, j])}\n"
            )

# per-site counts for the allelic likelihoods; columns interleave <clone>_ref, <clone>_alt in clone order
sites = pd.DataFrame({"chrom": chrom, "pos": pos, "bin": site_bin})
counts = pd.DataFrame(
    ad.reshape(len(chrom), -1).astype(np.int64),
    columns=[f"{s}_{a}" for s in passed for a in ("ref", "alt")],
)
pd.concat([sites, counts], axis=1).to_csv(
    snakemake.output.sites, sep="\t", index=False, compression={"method": "gzip", "compresslevel": 1}
)

print(f"{n_bins} bins x {n_clones} clones", file=sys.stderr)
