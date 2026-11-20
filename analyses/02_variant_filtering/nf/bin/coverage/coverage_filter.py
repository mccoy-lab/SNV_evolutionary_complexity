"""Per-clone coverage over the included bases, and which clones pass the coverage threshold.

Included bases: autosomal bases outside the site mask (COVERAGE_ACCESSIBLE). This runs before ASCAT, so CNV
regions are not excluded; the median depth is robust to CNVs covering a minority of the genome.
output table: one row per clone with
                included_mb                    size of the included bases
                mean_depth                     mosdepth's mean over the included bases
                median_depth                   largest depth that at least half of the included bases reach
                frac_1x, frac_10x, frac_20x    fraction of included bases at >= 1x, 10x, 20x
                pass, reason                   median_depth against config coverage.min_median_depth
drop: clones that fail, one per line (removed by COVERAGE_FILTER_VCF, which also removes every normal)
passed: clones that pass, one per line (the clones ASCAT runs on)
"""
import argparse
import json
import os
import sys

## setup
# Errors and notes go to stderr (the process log). Thresholds come from the coverage settings (JSON)
ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
ap.add_argument("--donor", required=True)
ap.add_argument("--accessible", required=True, help="BED of the included bases")
ap.add_argument("--clones", required=True, help="clones, one per line, in output order")
ap.add_argument("--dist", required=True, nargs="+", help="<clone>.mosdepth.region.dist.txt files")
ap.add_argument("--summary", required=True, nargs="+", help="<clone>.mosdepth.summary.txt files")
ap.add_argument("--params", required=True, help="coverage settings as JSON")
ap.add_argument("--table", required=True)
ap.add_argument("--drop", required=True)
ap.add_argument("--passed", required=True)
args = ap.parse_args()
cfg = {k: float(v) for k, v in json.loads(args.params).items()}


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
included = bed_bp(args.accessible)
rows = []
dists = {os.path.basename(f).removesuffix(".mosdepth.region.dist.txt"): f for f in args.dist}
summaries = {os.path.basename(f).removesuffix(".mosdepth.summary.txt"): f for f in args.summary}
clones = open(args.clones).read().split()
for sample in clones:
    dist, summary = dists[sample], summaries[sample]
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
with open(args.table, "w") as f:
    f.write("\t".join(rows[0]) + "\n")
    for r in rows:
        f.write("\t".join(str(v) for v in r.values()) + "\n")

# drop list: failing clones, one per line (empty if none fail)
failed = [r for r in rows if r["pass"] == "FALSE"]
with open(args.drop, "w") as f:
    f.writelines(r["sample"] + "\n" for r in failed)

# passed list: clones that pass, in clone order (empty if none pass)
with open(args.passed, "w") as f:
    f.writelines(r["sample"] + "\n" for r in rows if r["pass"] == "TRUE")

## notes to stderr
donor = args.donor
notes = [f"{donor}: {len(failed)} of {len(rows)} clones fail the coverage filter"]
for r in failed:
    notes.append(f"  {r['sample']}: median {r['median_depth']}x, {float(r['frac_10x']):.1%} at >= 10x ({r['reason']}); removed")
sys.stderr.write("\n".join(notes) + "\n")
