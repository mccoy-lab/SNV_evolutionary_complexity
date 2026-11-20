"""Arm-level and whole-chromosome CNAs per clone, from ASCAT's fitted copy-number segments (ASCAT_COLLECT).

For each clone and chromosome arm (CHROM_ARMS):
    fit_ok         ASCAT found a purity/ploidy fit; without one the clone has no segments, so nothing is called
    segmented_mb   part of the arm covered by any of the clone's ASCAT segments
    altered_mb     part of the arm covered by segments whose state is not neutral (relative to the clone's rounded
                   ploidy), split by state into gain_mb, loss_mb, cnloh_mb and imbalance_mb
    assessable     segmented_mb >= cna_mask.min_segmented_frac of the arm (acrocentric p arms have no ASCAT loci)
    altered_frac   altered_mb / segmented_mb
    arm_call       assessable and altered_frac >= cna_mask.min_arm_frac
    chrom_call     every assessable arm of the chromosome is called
    type           gain, loss, cnloh or imbalance: the state covering most of the altered span (NA if not called)
table: one row per clone and arm, called or not (for QC and plotting); every clone ASCAT ran on is listed
mask:  BED (chrom, 0-based start, end, sample, level) of what CNA_MASK_VCF sets to missing: the whole chromosome
       when chrom_call, otherwise each called arm. Sorted by chrom, start
"""
import argparse
import csv
import json
import sys
from collections import defaultdict

## setup
# Errors and notes go to stderr (the process log). Thresholds come from the cna_mask settings (JSON)
ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
ap.add_argument("--donor", required=True)
ap.add_argument("--regions", required=True, help="ASCAT segments of every clone (ASCAT_COLLECT)")
ap.add_argument("--summary", required=True, help="ASCAT per-clone summary (ASCAT_COLLECT)")
ap.add_argument("--arms", required=True, help="chromosome arms BED (CHROM_ARMS)")
ap.add_argument("--params", required=True, help="cna_mask settings as JSON")
ap.add_argument("--table", required=True)
ap.add_argument("--mask", required=True)
args = ap.parse_args()
cfg = {k: float(v) for k, v in json.loads(args.params).items()}

## arms: chrom -> [(arm, start, end)], in BED order
arms = defaultdict(list)
with open(args.arms) as f:
    for chrom, start, end, arm in (line.rstrip("\n").split("\t") for line in f if line.strip()):
        arms[chrom].append((arm, int(start), int(end)))
chrom_end = {c: max(e for _, _, e in a) for c, a in arms.items()}

## clones and whether ASCAT found a fit
fit_ok = {}
with open(args.summary) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        fit_ok[r["sample"]] = r["fit_ok"] == "TRUE"
samples = list(fit_ok)

## segments: sample -> chrom -> [(start, end, state)]
STATES = ("gain", "loss", "cnloh", "imbalance")
segs = defaultdict(lambda: defaultdict(list))
with open(args.regions) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        segs[r["sample"]][r["chrom"]].append((int(r["start"]), int(r["end"]), r["state"]))


def overlap(a0, a1, b0, b1):
    return max(0, min(a1, b1) - max(a0, b0))


## one row per clone and arm
rows = []
mask = []
for sample in samples:
    for chrom, chrom_arms in arms.items():
        arm_rows = []
        for arm, a0, a1 in chrom_arms:
            segmented = 0
            by_state = dict.fromkeys(STATES, 0)
            for s0, s1, state in segs[sample].get(chrom, []):
                bp = overlap(s0, s1, a0, a1)
                segmented += bp
                if state in by_state:
                    by_state[state] += bp
            altered = sum(by_state.values())
            assessable = segmented > 0 and segmented >= cfg["min_segmented_frac"] * (a1 - a0)
            frac = altered / segmented if segmented else None
            called = assessable and frac >= cfg["min_arm_frac"]
            arm_rows.append({
                "sample": sample, "fit_ok": str(fit_ok[sample]).upper(),
                "chrom": chrom, "arm": arm, "start": a0, "end": a1,
                "arm_mb": f"{(a1 - a0) / 1e6:.2f}",
                "segmented_mb": f"{segmented / 1e6:.2f}",
                "altered_mb": f"{altered / 1e6:.2f}",
                **{f"{k}_mb": f"{v / 1e6:.2f}" for k, v in by_state.items()},
                "altered_frac": "NA" if frac is None else f"{frac:.3f}",
                "assessable": str(assessable).upper(),
                "arm_call": str(called).upper(),
                "type": max(by_state, key=by_state.get) if called else "NA",
            })
        # whole chromosome: at least one assessable arm, and all assessable arms called
        assessed = [r for r in arm_rows if r["assessable"] == "TRUE"]
        whole = bool(assessed) and all(r["arm_call"] == "TRUE" for r in assessed)
        for r in arm_rows:
            r["chrom_call"] = str(whole).upper()
        rows.extend(arm_rows)
        # mask regions
        if whole:
            mask.append((chrom, 0, chrom_end[chrom], sample, "chromosome"))
        else:
            mask.extend((chrom, r["start"], r["end"], sample, f"arm_{r['arm']}") for r in arm_rows if r["arm_call"] == "TRUE")

## outputs
cols = ["sample", "fit_ok", "chrom", "arm", "start", "end", "arm_mb", "segmented_mb", "altered_mb",
        *(f"{k}_mb" for k in STATES), "altered_frac", "assessable", "arm_call", "chrom_call", "type"]
with open(args.table, "w") as f:
    f.write("\t".join(cols) + "\n")
    for r in rows:
        f.write("\t".join(str(r[c]) for c in cols) + "\n")

chrom_order = {c: i for i, c in enumerate(arms)}
with open(args.mask, "w") as f:
    for m in sorted(mask, key=lambda m: (chrom_order[m[0]], m[1], m[3])):
        f.write("\t".join(map(str, m)) + "\n")

## notes to stderr
donor = args.donor
masked = sorted({m[3] for m in mask})
notes = [f"{donor}: {len(masked)} of {len(samples)} clones have arm-level or whole-chromosome CNAs"]
for sample in masked:
    events = [f"{m[0]}{'' if m[4] == 'chromosome' else m[4][-1]}" for m in mask if m[3] == sample]
    notes.append(f"  {sample}: {', '.join(events)}")
nofit = [s for s in samples if not fit_ok[s]]
if nofit:
    notes.append(f"  no ASCAT fit, so not masked: {' '.join(nofit)}")
sys.stderr.write("\n".join(notes) + "\n")
