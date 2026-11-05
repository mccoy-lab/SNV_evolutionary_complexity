"""Arm-level and whole-chromosome CNAs per clone, from the ASCAT evidence segments (rule ascat_collect).

For each clone and chromosome arm (rule chrom_arms):
    segmented_mb   part of the arm covered by any of the clone's aspcf segments
    flagged_mb     part of the arm covered by flagged segments, split by evidence into
                   gain_mb / loss_mb (logR evidence, by the sign of logr_shift) and baf_only_mb (allelic imbalance
                   without a logR shift, e.g. cnLOH)
    assessable     segmented_mb >= cna_mask.min_segmented_frac of the arm (acrocentric p arms have no ASCAT loci)
    flagged_frac   flagged_mb / segmented_mb
    arm_call       assessable and flagged_frac >= cna_mask.min_arm_frac
    chrom_call     every assessable arm of the chromosome is called
    type           gain, loss or baf_only: the evidence covering most of the flagged span (NA if not called)
table: one row per clone and arm, called or not (for QC and plotting)
mask:  BED (chrom, 0-based start, end, sample, level) of what rule cna_mask_vcf sets to missing: the whole chromosome
       when chrom_call, otherwise each called arm. Sorted by chrom, start
"""
import csv
import sys
from collections import defaultdict

## setup
# Errors and notes go to the rule's log. Thresholds come from the config cna_mask block
sys.stderr = open(snakemake.log[0], "w")
cfg = {k: float(v) for k, v in snakemake.params.cfg.items()}

## arms: chrom -> [(arm, start, end)], in BED order
arms = defaultdict(list)
with open(snakemake.input.arms) as f:
    for chrom, start, end, arm in (line.rstrip("\n").split("\t") for line in f if line.strip()):
        arms[chrom].append((arm, int(start), int(end)))
chrom_end = {c: max(e for _, _, e in a) for c, a in arms.items()}

## segments: sample -> chrom -> [(start, end, flag, kind)]; the regions file is empty when no clone passed coverage
segs = defaultdict(lambda: defaultdict(list))
samples = []
with open(snakemake.input.regions) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r["sample"] not in segs:
            samples.append(r["sample"])
        flag = r["flag"] == "TRUE"
        # evidence kind of a flagged segment: logR (gain/loss by the shift's sign) wins over BAF
        if not flag:
            kind = None
        elif "logr" in r["evidence"]:
            kind = "gain" if float(r["logr_shift"]) > 0 else "loss"
        else:
            kind = "baf_only"
        segs[r["sample"]][r["chrom"]].append((int(r["start"]), int(r["end"]), flag, kind))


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
            by_kind = {"gain": 0, "loss": 0, "baf_only": 0}
            for s0, s1, flag, kind in segs[sample].get(chrom, []):
                bp = overlap(s0, s1, a0, a1)
                segmented += bp
                if flag:
                    by_kind[kind] += bp
            flagged = sum(by_kind.values())
            assessable = segmented > 0 and segmented >= cfg["min_segmented_frac"] * (a1 - a0)
            frac = flagged / segmented if segmented else None
            called = assessable and frac >= cfg["min_arm_frac"]
            arm_rows.append({
                "sample": sample, "chrom": chrom, "arm": arm, "start": a0, "end": a1,
                "arm_mb": f"{(a1 - a0) / 1e6:.2f}",
                "segmented_mb": f"{segmented / 1e6:.2f}",
                "flagged_mb": f"{flagged / 1e6:.2f}",
                "gain_mb": f"{by_kind['gain'] / 1e6:.2f}",
                "loss_mb": f"{by_kind['loss'] / 1e6:.2f}",
                "baf_only_mb": f"{by_kind['baf_only'] / 1e6:.2f}",
                "flagged_frac": "NA" if frac is None else f"{frac:.3f}",
                "assessable": str(assessable).upper(),
                "arm_call": str(called).upper(),
                "type": max(by_kind, key=by_kind.get) if called else "NA",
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
cols = ["sample", "chrom", "arm", "start", "end", "arm_mb", "segmented_mb", "flagged_mb", "gain_mb", "loss_mb",
        "baf_only_mb", "flagged_frac", "assessable", "arm_call", "chrom_call", "type"]
with open(snakemake.output.table, "w") as f:
    f.write("\t".join(cols) + "\n")
    for r in rows:
        f.write("\t".join(str(r[c]) for c in cols) + "\n")

chrom_order = {c: i for i, c in enumerate(arms)}
with open(snakemake.output.mask, "w") as f:
    for m in sorted(mask, key=lambda m: (chrom_order[m[0]], m[1], m[3])):
        f.write("\t".join(map(str, m)) + "\n")

## notes to the log and to Snakemake's output
donor = snakemake.wildcards.donor
masked = sorted({m[3] for m in mask})
notes = [f"{donor}: {len(masked)} of {len(samples)} clones have arm-level or whole-chromosome CNAs"]
for sample in masked:
    events = [f"{m[0]}{'' if m[4] == 'chromosome' else m[4][-1]}" for m in mask if m[3] == sample]
    notes.append(f"  {sample}: {', '.join(events)}")
for out in (sys.stderr, sys.__stderr__):
    out.write("\n".join(notes) + "\n")
