"""Per-clone coverage over the included bases, and which clones pass the coverage threshold.

Included bases: autosomal bases outside the site mask (rule coverage_accessible). This runs before ASCAT, so CNV
regions are not excluded; the median depth is robust to CNVs covering a minority of the genome.
output table: one row per clone with
                included_mb                    size of the included bases
                mean_depth                     mosdepth's mean over the included bases
                median_depth                   largest depth that at least half of the included bases reach
                frac_1x, frac_10x, frac_20x    fraction of included bases at >= 1x, 10x, 20x
                pass, reason                   median_depth against config coverage.min_median_depth
drop: clones that fail, one per line (removed by rule coverage_filter_vcf, which also removes every normal)
passed: clones that pass, one per line (the clones ASCAT runs on)
"""
import os
import sys

## setup
# Errors and notes go to the rule's log. Thresholds come from the config coverage block
sys.stderr = open(snakemake.log[0], "w")
cfg = {k: float(v) for k, v in snakemake.params.cfg.items()}


## readers for the BED and mosdepth outputs


def bed_bp(path):
    # total bases in a BED (chrom, 0-based start, end), skipping blank lines
    with open(path) as f:
        return sum(int(end) - int(start) for _, start, end, *_ in (line.rstrip("\n").split("\t") for line in f if line.strip()))


def depth_distribution(path):
    # mosdepth region dist: chrom, depth, fraction of bases at >= depth; the 'total' rows cover all included bases.
    cum = {}
    with open(path) as f:
        for line in f:
            chrom, depth, frac = line.split("\t")
            if chrom == "total":
                cum[int(depth)] = float(frac)
    return cum


def mean_depth(path):
    # mosdepth summary: chrom, length, bases, mean, min, max; total_region is the mean over the --by regions
    with open(path) as f:
        for line in f:
            fields = line.rstrip("\n").split("\t")
            if fields[0] == "total_region":
                return float(fields[3])
    raise ValueError(f"no total_region row in {path}")


## one row per clone
# Inputs are in the same clone order for dist and summary; the clone name is the per-clone output directory.
# Every clone is measured over the same included bases.
included = bed_bp(snakemake.input.accessible)
rows = []
for dist, summary in zip(snakemake.input.dist, snakemake.input.summary):
    sample = os.path.basename(os.path.dirname(dist))
    cum = depth_distribution(dist)
    # median: the largest depth that at least half of the included bases reach (0 if none)
    median = max((d for d, f in cum.items() if f >= 0.5), default=0)
    # depths above the clone's maximum are absent from the distribution, so they count as 0
    frac = {d: cum.get(d, 0.0) for d in (1, 10, 20)}
    # filter
    reasons = []
    if median < cfg["min_median_depth"]:
        reasons.append(f"median_depth<{cfg['min_median_depth']:g}")
    rows.append({
        "sample": sample,
        "included_mb": f"{included / 1e6:.2f}",
        "mean_depth": f"{mean_depth(summary):.2f}",
        "median_depth": median,
        "frac_1x": f"{frac[1]:.4f}",
        "frac_10x": f"{frac[10]:.4f}",
        "frac_20x": f"{frac[20]:.4f}",
        "pass": "FALSE" if reasons else "TRUE",
        "reason": ",".join(reasons) or "NA",
    })

## outputs
# table: header from the row keys, then one line per clone
with open(snakemake.output.table, "w") as f:
    f.write("\t".join(rows[0]) + "\n")
    for r in rows:
        f.write("\t".join(str(v) for v in r.values()) + "\n")

# drop list: failing clones, one per line (empty if none fail)
failed = [r for r in rows if r["pass"] == "FALSE"]
with open(snakemake.output.drop, "w") as f:
    f.writelines(r["sample"] + "\n" for r in failed)

# passed list: clones that pass, in clone order (empty if none pass)
with open(snakemake.output.passed, "w") as f:
    f.writelines(r["sample"] + "\n" for r in rows if r["pass"] == "TRUE")

## notes to the log and to Snakemake's output
donor = snakemake.wildcards.donor
notes = [f"{donor}: {len(failed)} of {len(rows)} clones fail the coverage filter"]
for r in failed:
    notes.append(f"  {r['sample']}: median {r['median_depth']}x, {float(r['frac_10x']):.1%} at >= 10x ({r['reason']}); removed")
for out in (sys.stderr, sys.__stderr__):
    out.write("\n".join(notes) + "\n")
