"""Per-clone QC at germline het panel sites.

median_dp       median clone depth across panel sites
het_detection   per-chromosome fraction of panel sites where both alleles are seen in
                >= min_allele_reads reads, median across chromosomes; an estimate of how often a
                clonal het variant would be detected in this clone
hom_rate        per-chromosome fraction of covered panel sites (DP >= min_sample_dp) showing only one
                allele, median across chromosomes; high values across most chromosomes suggest a
                sample swap or different individual
Both allelic metrics take the median across chromosomes so LOH on a few chromosomes does not fail
a clone; those regions are handled by CNV masking instead.
"""

import sys

import numpy as np

sys.stderr = open(snakemake.log[0], "w")

t = snakemake.params.thresholds
min_dp = snakemake.params.min_sample_dp
k = t["min_allele_reads"]

panel = np.load(snakemake.input.npz)
ad = panel["ad"].astype(np.int32)
chrom = panel["chrom"]
samples = panel["samples"]

ref, alt = ad[:, :, 0], ad[:, :, 1]
dp = ref + alt
covered = dp >= min_dp
one_allele = covered & ((ref == 0) | (alt == 0))
detected = (ref >= k) & (alt >= k)
in_chrom = [chrom == c for c in np.unique(chrom)]

rows = []
for j, s in enumerate(samples):
    det_by_chrom = [detected[m, j].mean() for m in in_chrom]
    hom_by_chrom = [one_allele[m, j].sum() / covered[m, j].sum() for m in in_chrom if covered[m, j].any()]
    metrics = dict(
        median_dp=float(np.median(dp[:, j])),
        het_detection=float(np.median(det_by_chrom)),
        hom_rate=float(np.median(hom_by_chrom)) if hom_by_chrom else float("nan"),
    )
    reasons = []
    if metrics["median_dp"] < t["min_median_dp"]:
        reasons.append("median_dp")
    if metrics["het_detection"] < t["min_het_detection"]:
        reasons.append("het_detection")
    if not metrics["hom_rate"] <= t["max_hom_rate"]:
        reasons.append("hom_rate")
    rows.append((s, metrics, reasons))

with open(snakemake.output.tsv, "w") as f:
    f.write("sample\tmedian_dp\thet_detection\thom_rate\tpass\tfail_reasons\n")
    for s, m, r in rows:
        f.write(
            f"{s}\t{m['median_dp']:.1f}\t{m['het_detection']:.4f}\t{m['hom_rate']:.4f}"
            f"\t{not r}\t{','.join(r)}\n"
        )

passed = [s for s, _, r in rows if not r]
if not passed:
    raise ValueError("No clones passed sample QC")
with open(snakemake.output.passed, "w") as f:
    f.writelines(f"{s}\n" for s in passed)

print(f"{len(passed)}/{len(rows)} clones passed QC", file=sys.stderr)
