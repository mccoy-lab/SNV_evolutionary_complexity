"""Bin germline het panel sites and compute per-clone CNV signals.

Bins hold bin_n_sites consecutive panel sites within a chromosome (a short trailing bin is merged
into the previous one). Per clone and bin:
  logr         log2 of the clone's depth ratio (bin depth / clone median bin depth) over a per-bin
               reference: the median ratio across clones that look allelically normal in that bin
               (mbaf_excess and het_loss below the call thresholds), so an event shared by most
               clones does not shift the reference; gains ~ +0.58, single-copy losses ~ -1
  mbaf_excess  median |VAF - 0.5| at covered sites minus the clone's genome-wide median, so the
               binomial noise floor is removed; gains ~ +0.08 or more, LOH ~ +0.4
  het_loss     fraction of covered sites showing only one allele; LOH ~ 1, normal ~ 0
Covered = DP >= min_sample_dp. Allelic signals are NA when a bin has too few covered sites.
"""

import gzip
import sys

import numpy as np

sys.stderr = open(snakemake.log[0], "w")

cnv = snakemake.params.cnv
min_dp = snakemake.params.min_sample_dp
bin_n = cnv["bin_n_sites"]
min_covered = max(10, int(cnv["min_bin_frac_covered"] * bin_n))

panel = np.load(snakemake.input.npz)
passed = [line.strip() for line in open(snakemake.input.passed) if line.strip()]
cols = [list(panel["samples"]).index(s) for s in passed]
ad = panel["ad"][:, cols, :].astype(np.float64)
chrom, pos = panel["chrom"], panel["pos"]

ref, alt = ad[:, :, 0], ad[:, :, 1]
dp = ref + alt
covered = dp >= min_dp
with np.errstate(invalid="ignore", divide="ignore"):
    dev = np.where(covered, np.abs(alt / dp - 0.5), np.nan)
one_allele = np.where(covered, (ref == 0) | (alt == 0), np.nan)

# bin boundaries within each chromosome, in panel order
bins = []
for c in dict.fromkeys(chrom):
    idx = np.flatnonzero(chrom == c)
    starts = list(range(0, len(idx), bin_n))
    if len(starts) > 1 and len(idx) - starts[-1] < bin_n / 2:
        starts.pop()
    ends = starts[1:] + [len(idx)]
    bins += [(c, idx[s], idx[e - 1] + 1) for s, e in zip(starts, ends)]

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

mbaf_excess = mbaf - np.nanmedian(mbaf, axis=0)

# depth reference per bin from allelically normal clones; all clones if too few are normal
call = cnv["call"]
normal = (mbaf_excess <= call["mirrored_baf_excess"]) & (het_loss <= call["het_loss_frac"])
ratio = depth / np.median(depth, axis=0)
reference = np.median(ratio, axis=1)
n_normal = normal.sum(axis=1)
use = n_normal >= cnv["min_reference_clones"]
for b in np.flatnonzero(use):
    reference[b] = np.median(ratio[b, normal[b]])
print(f"{(~use).sum()} bins with < {cnv['min_reference_clones']} allelically normal clones use all clones as reference",
      file=sys.stderr)
with np.errstate(divide="ignore", invalid="ignore"):
    logr = np.log2(ratio / reference[:, None])
logr[~np.isfinite(logr)] = np.nan

with gzip.open(snakemake.output.bins, "wt") as f:
    f.write("sample\tchrom\tbin\tstart\tend\tn_sites\tlogr\tmbaf_excess\thet_loss\n")
    for j, s in enumerate(passed):
        for b, (c, lo, hi) in enumerate(bins):
            f.write(
                f"{s}\t{c}\t{b}\t{pos[lo] - 1}\t{pos[hi - 1]}\t{n_sites[b]}"
                f"\t{logr[b, j]:.4f}\t{mbaf_excess[b, j]:.4f}\t{het_loss[b, j]:.4f}\n"
            )

print(f"{n_bins} bins x {n_clones} clones", file=sys.stderr)
