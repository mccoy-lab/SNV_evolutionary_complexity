#!/usr/bin/env python3
"""
Collect the per-step filter-ledger tables of one donor

Input rows (no header): donor, step_order, step, level, status, reason, type, sample, n
  level allele:   removed (by reason) and, where a step measured it, retained ALT alleles, by type; only SNV alleles
                  (type snp) are kept, as the other types (indel, MNP, '*', complex) all leave at the SNV-only step
  level sample:   each sample removed (normal, excluded, coverage) or retained (clone) at the sample-removal step
  level genotype: per clone, genotypes called / CNA-masked (by level) / missing (no-call)

Outputs
  ledger:       every step in order. Allele rows: removed by reason, and retained derived as the previous step's
                retained minus this step's removals (each allele is removed once, at the first step it fails), so
                the flows of an alluvial plot follow from it. Sample and genotype rows are copied as they are.
  sample_fates: one row per sample: its fate at sample removal and its genotypes at the CNA mask + PASS sites.
The derived retained counts are checked against the steps that measured them; differences go to the log.
"""

import csv
from collections import defaultdict

COLS = ["donor", "step_order", "step", "level", "status", "reason", "type", "sample", "n"]


def main(tables, ledger_out, fates_out, log_out):
    rows = []
    for t in tables:
        with open(t) as fh:
            for r in csv.reader(fh, delimiter="\t"):
                if r:
                    rows.append(dict(zip(COLS, r)))
    for r in rows:
        r["step_order"], r["n"] = int(r["step_order"]), int(r["n"])
    donor = rows[0]["donor"] if rows else "."

    steps = sorted({(r["step_order"], r["step"]) for r in rows})
    alle = [r for r in rows if r["level"] == "allele" and r["type"] == "snp"]
    types = ["snp"]
    removed = defaultdict(int)                 # (order, type, reason) -> n
    reasons = defaultdict(list)                # order -> reasons in first-seen order
    measured = {}                              # (order, type) -> retained
    for r in alle:
        o, t = r["step_order"], r["type"]
        if r["status"] == "removed":
            removed[o, t, r["reason"]] += r["n"]
            if r["reason"] not in reasons[o]:
                reasons[o].append(r["reason"])
        elif r["status"] == "retained":
            measured[o, t] = measured.get((o, t), 0) + r["n"]

    out, log = [], []
    for t in types:
        kept = measured.get((0, t), 0)
        for o, step in steps:
            if o == 0:
                out.append([donor, o, step, "allele", "retained", ".", t, ".", kept])
                continue
            for reason in reasons[o]:
                n = removed.get((o, t, reason), 0)
                out.append([donor, o, step, "allele", "removed", reason, t, ".", n])
                kept -= n
            out.append([donor, o, step, "allele", "retained", ".", t, ".", kept])
            if (o, t) in measured and measured[o, t] != kept:
                log.append(f"step {o} {step}, {t}: derived retained {kept} != measured {measured[o, t]}")
    other = [r for r in rows if r["level"] != "allele"]
    out += [[r[c] for c in COLS] for r in sorted(other, key=lambda r: (r["step_order"], r["sample"], r["reason"]))]

    with open(ledger_out, "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for r in out:
            fh.write("\t".join(map(str, r)) + "\n")

    # per-sample fates
    fate = {r["sample"]: (r["status"], r["reason"]) for r in rows if r["level"] == "sample" and r["step"] != "clonality"}
    clonality = {r["sample"]: r["reason"] for r in rows if r["level"] == "sample" and r["step"] == "clonality"}
    gt = defaultdict(lambda: defaultdict(int))
    for r in rows:
        if r["level"] == "genotype":
            key = ("cna_mask_step" if r["step"] == "cna_mask" else "pass_sites") + ":" + r["reason"]
            gt[r["sample"]][key] += r["n"]
    gcols = sorted({k for s in gt.values() for k in s})
    with open(fates_out, "w") as fh:
        fh.write("\t".join(["sample", "status", "reason", "clonality"] + gcols) + "\n")
        for s in sorted(set(fate) | set(gt) | set(clonality)):
            st, rs = fate.get(s, ("retained", "clone"))
            fh.write("\t".join([s, st, rs, clonality.get(s, "NA")] + [str(gt[s].get(k, 0)) if s in gt else "NA" for k in gcols]) + "\n")

    with open(log_out, "w") as fh:
        fh.write("\n".join(log) + ("\n" if log else "") + f"{len(log)} retained-count mismatches\n")


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("--tables", required=True, nargs="+", help="per-step ledger tables")
    ap.add_argument("--ledger", required=True)
    ap.add_argument("--fates", required=True)
    ap.add_argument("--log", required=True, help="retained-count mismatches")
    a = ap.parse_args()
    main(a.tables, a.ledger, a.fates, a.log)
