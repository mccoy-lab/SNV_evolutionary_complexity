"""Build the germline het panel from candidate sites.

A site is kept when, across clones:
  - at least min_frac_covered of clones have DP >= min_sample_dp
  - at least min_het_clones covered clones have VAF within het_vaf_range
  - mean clone depth is within site_mean_dp_range x the donor median
Only a few clones need to be het, so a site stays in the panel even when a CNV/LOH affects most
clones; the known-polymorphism restriction upstream is what keeps somatic variants out.

AD is read with `bcftools query` and filtered in chunks; missing AD values count as 0 reads.
"""

import subprocess
import sys

import numpy as np
import pandas as pd

sys.stderr = open(snakemake.log[0], "w")

CHUNK_SITES = 200_000

p = snakemake.params.panel
min_dp = p["min_sample_dp"]
het_lo, het_hi = p["het_vaf_range"]
dp_lo, dp_hi = p["site_mean_dp_range"]

clones = [line.strip() for line in open(snakemake.input.clones) if line.strip()]

samples = subprocess.run(
    ["bcftools", "query", "-l", snakemake.input.bcf], check=True, capture_output=True, text=True
).stdout.split()
idx = {s: i for i, s in enumerate(samples)}
ci = np.array([idx[s] for s in clones])

query = subprocess.Popen(
    ["bcftools", "query", "-f", r"%CHROM\t%POS[\t%AD{0}\t%AD{1}]\n", snakemake.input.bcf],
    stdout=subprocess.PIPE, text=True,
)
reader = pd.read_csv(
    query.stdout, sep="\t", header=None, na_values=".", chunksize=CHUNK_SITES,
    dtype={0: str, 1: np.int64, **{k: np.float64 for k in range(2, 2 + 2 * len(samples))}},
)

counts = dict(candidates=0, low_coverage=0, too_few_het=0)
chroms, positions, ads = [], [], []
for chunk in reader:
    raw = chunk.iloc[:, 2:].to_numpy().reshape(len(chunk), len(samples), 2)
    no_ad = np.isnan(raw).all(axis=(1, 2))  # AD absent for every sample
    ad = np.nan_to_num(raw, nan=0).astype(np.int64)
    counts["candidates"] += len(chunk)

    c = ad[:, ci]
    dp = c.sum(axis=2)
    cov = dp >= min_dp
    low_coverage = no_ad | (cov.sum(axis=1) < p["min_frac_covered"] * len(ci))
    with np.errstate(invalid="ignore", divide="ignore"):
        vaf = c[:, :, 1] / dp
    n_het = (cov & (vaf >= het_lo) & (vaf <= het_hi)).sum(axis=1)
    too_few_het = ~low_coverage & (n_het < p["min_het_clones"])
    counts["low_coverage"] += int(low_coverage.sum())
    counts["too_few_het"] += int(too_few_het.sum())

    passed = ~(low_coverage | too_few_het)
    chroms.extend(chunk.iloc[:, 0].to_numpy()[passed])
    positions.extend(chunk.iloc[:, 1].to_numpy()[passed])
    ads.append(np.minimum(c[passed], np.iinfo(np.uint16).max).astype(np.uint16))

if query.wait() != 0:
    raise subprocess.CalledProcessError(query.returncode, query.args)
if not chroms:
    raise ValueError("No sites passed the germline het panel filters")

ad = np.concatenate(ads)  # (sites, clones, [ref, alt])
mean_dp = ad.sum(axis=2).mean(axis=1)
median_dp = np.median(mean_dp)
keep = (mean_dp >= dp_lo * median_dp) & (mean_dp <= dp_hi * median_dp)
counts["site_depth"] = int((~keep).sum())
counts["panel"] = int(keep.sum())

np.savez_compressed(
    snakemake.output.npz,
    chrom=np.array(chroms)[keep],
    pos=np.array(positions, dtype=np.int64)[keep],
    ad=ad[keep],
    samples=np.array(clones),
)

with open(snakemake.output.summary, "w") as f:
    f.write("metric\tvalue\n")
    for k in ("candidates", "low_coverage", "too_few_het", "site_depth", "panel"):
        f.write(f"{k}\t{counts[k]}\n")
    f.write(f"median_site_mean_dp\t{median_dp:.2f}\n")
    for chrom in dict.fromkeys(chroms):
        f.write(f"panel_{chrom}\t{int(((np.array(chroms) == chrom) & keep).sum())}\n")

print(counts, file=sys.stderr)
