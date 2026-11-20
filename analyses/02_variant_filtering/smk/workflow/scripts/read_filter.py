#!/usr/bin/env python3
"""
Read-level filter of the SNV filter's PASS alleles: alignment of the reads that carry the mutant allele
(reads counted as Sequoia recommends, cgpVAF -mq 30 -bq 25; asmd and clpm are the ASMD >= 140 and CLPM = 0
filters applied to CaVEMan output in Sanger's clone studies, e.g. Mitchell et al. 2022)

Input: the snv_filter VCF (biallelic SNVs, multiallelic sites split). Only its PASS records are read and written.
For each allele, the reads of its carrier clones are pooled (a carrier is defined as in snv_filter: NV >=
carrier_min_alt and VAF >= vaf_present, doubled at hemizygous sites). Per carrier BAM, reads that are unmapped,
secondary, supplementary, duplicates or QC-fail are skipped, and so are reads with MAPQ < min_read_mapq or base
quality < min_base_qual at the site (Sequoia's read counting: cgpVAF -mq 30 -bq 25). Each fragment counts once
(the first mate that passes).
A read is a mutant read when its base at the site is the ALT, a REF read when it is the REF.

Per allele, over the pooled mutant reads:
  n_mut_reads          mutant fragments
  as_deficit_median    median of (read length - AS), with AS the aligner's alignment score (BWA: match +1,
                       mismatch -4, so a 151 bp read with only the SNV has AS 146 and deficit 5; ASMD
                       >= 140 at 151 bp is a deficit <= 11). Soft-clipped bases lower AS and so count too.
  clip_median          median soft-clipped bases (CaVEMan CLPM)
  clip_frac            share of mutant reads with any soft-clipping
  mapq_median          median MAPQ (CaVEMan MQ)
  pos_median           median distance of the ALT base from the nearer read end, in read coordinates (CaVEMan RP)
  bq25_frac            share of ALT bases with base quality >= 25 (CaVEMan DTH)
  fwd, rev             mutant fragments by strand (read 1 orientation)
and, for comparison, ref_as_deficit_median and ref_clip_median over the carriers' REF reads.

Runs in two steps so the BAM work can be split across chromosomes:
  metrics  (one job per chromosome) the read metrics of each PASS allele, as a TSV
  apply    (one job per donor) the flags, soft-masked VCF of the PASS alleles, statistics, summary and ledger

Flags (FILTER IDs); a flag whose threshold is null in the config is off:
  few_mut_reads  n_mut_reads < min_mut_reads (too few mutant reads for the medians); min_mut_reads: auto sets it
                 per donor from its depth (calibrate_min_mut_reads)
  asmd           as_deficit_median > max_as_deficit
  clpm           clip_median > max_clip_median
  mut_mapq       mapq_median < min_mut_mapq
  read_end       pos_median < min_pos_median
  low_bq         bq25_frac < min_bq25_frac
  strand         n_mut_reads >= strand_min_reads and the minor strand has < strand_min_frac of the mutant reads
"""

import argparse
import gzip
import json
import logging
import math
import sys
import time

import numpy as np
import pysam
from cyvcf2 import VCF, Writer

FLAGS = {
    "few_mut_reads": "Too few mutant reads in the carrier clones for the read-level metrics",
    "asmd": "Median alignment-score deficit (read length - AS) of mutant reads above the threshold (CaVEMan ASMD)",
    "clpm": "Median soft-clipped bases of mutant reads above the threshold (CaVEMan CLPM)",
    "mut_mapq": "Median mapping quality of mutant reads below the threshold (CaVEMan MQ)",
    "read_end": "Mutant base near the read ends: median distance below the threshold (CaVEMan RP)",
    "low_bq": "Share of mutant bases with base quality >= 25 below the threshold (CaVEMan DTH)",
    "strand": "Mutant reads (nearly) all on one strand",
}
METRICS = ["n_carriers", "n_mut_reads", "n_ref_reads", "as_deficit_median", "clip_median", "clip_frac",
           "mapq_median", "pos_median", "bq25_frac", "fwd", "rev", "ref_as_deficit_median", "ref_clip_median"]
SKIP = 0x4 | 0x100 | 0x200 | 0x400 | 0x800   # unmapped, secondary, QC-fail, duplicate, supplementary

# hg38 pseudoautosomal regions (1-based, inclusive), as in snv_filter.py
PAR = {"chrX": [(10001, 2781479), (155701383, 156030895)], "chrY": [(10001, 2781479), (56887903, 57217415)]}

log = logging.getLogger("read_filter")


def hemizygous(chrom, pos, male):
    if not male or chrom not in PAR:
        return False
    return not any(s <= pos <= e for s, e in PAR[chrom])


def int_field(v, name, n):
    """FORMAT integer field as float array (n, k), NaN where missing."""
    a = v.format(name)
    if a is None:
        return np.full((n, 1), np.nan)
    a = a.astype(float)
    a[a <= -2147483647] = np.nan
    return a


def carriers(v, n, P, male):
    """Carrier clones of a biallelic SNV record, as in snv_filter.py."""
    ad = int_field(v, "AD", n)
    nv = ad[:, 1] if ad.shape[1] > 1 else np.full(n, np.nan)
    dp = int_field(v, "DP", n)[:, 0]
    nr = np.fmax(np.where(np.isnan(dp), ad[:, 0] + nv, dp), nv)
    ok = (v.gt_types != 2) & ~np.isnan(nv) & ~np.isnan(nr) & (nr > 0)
    scale = 2.0 if hemizygous(v.CHROM, v.POS, male) else 1.0
    with np.errstate(invalid="ignore", divide="ignore"):
        return ok & (nv >= P["carrier_min_alt"]) & (nv / nr >= P["vaf_present"] * scale)


def median(x):
    return float(np.median(x)) if len(x) else math.nan


def site_reads(bam, chrom, pos, ref, alt, mut, refr, seen, min_mapq=0, min_bq=0):
    """Add the mutant and REF reads of one BAM at a 1-based position to the lists `mut` and `refr`.
    Reads with MAPQ < min_mapq, and reads whose base at the site has quality < min_bq, are not counted."""
    p0 = pos - 1
    for r in bam.fetch(chrom, p0, pos):
        if r.flag & SKIP or r.query_name in seen or r.mapping_quality < min_mapq:
            continue
        qp = None
        for q, rp in r.get_aligned_pairs(matches_only=True):
            if rp == p0:
                qp = q
                break
            if rp > p0:
                break
        if qp is None:                     # deletion or skip at the site
            continue
        base = r.query_sequence[qp]
        if base != alt and base != ref:
            continue
        quals = r.query_qualities
        if quals is not None and quals[qp] < min_bq:
            continue                       # not counted; the other mate, if it covers the site, still can be
        seen.add(r.query_name)
        length = r.infer_read_length() or r.query_length
        clip = sum(n for op, n in (r.cigartuples or ()) if op == 4)
        a_s = r.get_tag("AS") if r.has_tag("AS") else None
        rec = (length - a_s if a_s is not None else math.nan, clip)
        if base == ref:
            refr.append(rec)
            continue
        mut.append(rec + (r.mapping_quality, min(qp, r.query_length - 1 - qp),
                          quals[qp] >= 25 if quals is not None else math.nan,
                          r.is_reverse == r.is_read2))     # fragment on the forward strand


def metrics(args):
    """Scatter: read metrics of the PASS alleles on one chromosome."""
    P = json.loads(args.params)
    male = args.sex == "M"
    bams = json.loads(args.bams)
    vcf = VCF(args.vcf)
    samples = list(vcf.samples)
    n = len(samples)
    if missing := [s for s in samples if s not in bams]:
        sys.exit(f"no BAM for {', '.join(missing)}")
    handles = {}
    n_sites, n_no_as, start = 0, 0, time.monotonic()
    with gzip.open(args.out, "wt") as fh:
        fh.write("\t".join(["chrom", "pos", "ref", "alt"] + METRICS) + "\n")
        for v in vcf(args.chrom):
            if v.FILTER is not None:        # cyvcf2: None means PASS
                continue
            car = carriers(v, n, P, male)
            mut, refr = [], []
            for i in np.flatnonzero(car):
                s = samples[i]
                if s not in handles:
                    handles[s] = pysam.AlignmentFile(bams[s][0], index_filename=bams[s][1])
                site_reads(handles[s], v.CHROM, v.POS, v.REF, v.ALT[0], mut, refr, set(),
                           P.get("min_read_mapq", 0), P.get("min_base_qual", 0))
            m = np.array(mut, float).reshape(-1, 6)
            rr = np.array(refr, float).reshape(-1, 2)
            if len(m) and np.isnan(m[:, 0]).all():
                n_no_as += 1
            vals = [int(car.sum()), len(m), len(rr),
                    median(m[~np.isnan(m[:, 0]), 0]), median(m[:, 1]),
                    float((m[:, 1] > 0).mean()) if len(m) else math.nan,
                    median(m[:, 2]), median(m[:, 3]),
                    float(np.nanmean(m[:, 4])) if len(m) and not np.isnan(m[:, 4]).all() else math.nan,
                    int(m[:, 5].sum()), int(len(m) - m[:, 5].sum()),
                    median(rr[~np.isnan(rr[:, 0]), 0]), median(rr[:, 1])]
            fh.write("\t".join([v.CHROM, str(v.POS), v.REF, v.ALT[0]] + [fmt(x) for x in vals]) + "\n")
            n_sites += 1
            if n_sites % 1000 == 0:
                log.info(f"{n_sites:,} PASS alleles, at {v.CHROM}:{v.POS}, {time.monotonic() - start:.0f}s")
    for h in handles.values():
        h.close()
    vcf.close()
    if n_no_as:
        log.warning(f"{n_no_as} alleles have mutant reads without an AS tag: their as_deficit_median is NA")
    log.info(f"{n_sites:,} PASS alleles on {args.chrom}, {len(handles)} BAMs opened, "
             f"{time.monotonic() - start:.0f}s")


def fmt(x):
    if isinstance(x, (float, np.floating)):
        return "NA" if math.isnan(x) else f"{x:.6g}"
    return str(x)


def binom_pmf(d, p):
    """Binomial(d, p) probabilities of 0..d."""
    n = np.arange(d + 1)
    lg = np.array([math.lgamma(x + 1) for x in range(d + 1)])
    return np.exp(lg[d] - lg[n] - lg[d - n] + n * math.log(p) + (d - n) * math.log1p(-p))


def calibrate_min_mut_reads(S, autosomal, other_flags, P):
    """Depth-based min_mut_reads for min_mut_reads: auto.

    Real private SNVs: a clonal SNV private to one clone is modelled from the donor's shared autosomal alleles
    (>= 2 carriers) that no other enabled flag removes and whose counted reads support the call (mutant reads >=
    carrier_min_alt per carrier, pooled VAF >= vaf_present; alleles the caller placed but the BAM reads do not show
    are left out). Its depth is drawn from their per-carrier depth, its mutant reads are binomial at their median
    pooled VAF, and it is called when mutant reads >= carrier_min_alt and VAF >= vaf_present. This gives q(n), the
    share of called real private SNVs with n mutant reads.

    Observed private SNVs: autosomal alleles with one carrier that no other enabled flag removes, counted by n.
    Their high-n tail (n with q(>= n) <= 0.25), where noise is rare, sets the number of real private SNVs R, and
    precision(n) = min(1, R q(n) / observed(n)). The threshold is the smallest k such that every n from k up to
    the tail has precision >= min_mut_reads_precision, within min_mut_reads_floor and min_mut_reads_ceiling.
    Returns (k, calibration details)."""
    floor, ceiling = P.get("min_mut_reads_floor") or 1, P.get("min_mut_reads_ceiling")
    nc, mut, tot = S["n_carriers"], S["n_mut_reads"], S["n_mut_reads"] + S["n_ref_reads"]
    with np.errstate(invalid="ignore", divide="ignore"):
        supported = (mut >= P["carrier_min_alt"] * nc) & (mut / tot >= P["vaf_present"])
    use = (nc >= 2) & autosomal & ~other_flags & supported
    private = (nc == 1) & autosomal & ~other_flags & ~np.isnan(mut)
    n = int(use.sum())
    if n < 100 or not private.any():
        log.warning(f"min_mut_reads auto: {n} calibration alleles (shared, supported, autosomal) and "
                    f"{int(private.sum())} private alleles; using the floor {floor}")
        return floor, {"min_mut_reads_calibration_alleles": n}

    nmax = 1000
    depth = np.minimum(np.rint(tot[use] / nc[use]).astype(int), nmax)
    vaf = float(np.clip(np.median(mut[use] / tot[use]), 0.01, 0.99))
    q = np.zeros(nmax + 2)
    for d, c in zip(*np.unique(depth, return_counts=True)):
        reads = np.arange(d + 1)
        q[: d + 1] += c * binom_pmf(d, vaf) * ((reads >= P["carrier_min_alt"]) & (reads >= P["vaf_present"] * d))
    q /= q.sum()
    tail_q = np.cumsum(q[::-1])[::-1]                     # tail_q[n]: share of real private SNVs with >= n reads
    obs = np.bincount(np.minimum(mut[private], nmax + 1).astype(int), minlength=nmax + 2).astype(float)
    tail = int(np.flatnonzero(tail_q <= 0.25).min())
    real = obs[tail:].sum() / tail_q[tail]
    with np.errstate(invalid="ignore", divide="ignore"):
        prec = np.where(obs > 0, np.minimum(1.0, real * q / obs), 1.0)
    k = tail
    while k > P["carrier_min_alt"] and prec[k - 1] >= P["min_mut_reads_precision"]:
        k -= 1
    k = max(k, floor) if ceiling is None else min(max(k, floor), ceiling)
    info = {"min_mut_reads_calibration_alleles": n, "min_mut_reads_depth_median": float(np.median(depth)),
            "min_mut_reads_vaf": round(vaf, 4), "min_mut_reads_real_private": round(float(real)),
            "min_mut_reads_precision_at": round(float(prec[k]), 4),
            "min_mut_reads_precision_below": round(float(prec[k - 1]), 4) if k > 0 else None,
            "min_mut_reads_expected_sensitivity": round(float(tail_q[k]), 4)}
    log.info(f"min_mut_reads auto: {k} ({n:,} shared supported autosomal alleles: median per-carrier depth "
             f"{info['min_mut_reads_depth_median']:g}, VAF {vaf:.3f}; ~{real:,.0f} real private SNVs; precision "
             f"{prec[k]:.2f} at {k} mutant reads, {prec[k - 1]:.2f} at {k - 1}; a real private SNV keeps >= {k} "
             f"mutant reads with probability {tail_q[k]:.2f})")
    log.info("min_mut_reads auto, private alleles by mutant reads (n: observed, expected real, precision): " +
             "; ".join(f"{i}: {obs[i]:,.0f}, {real * q[i]:,.0f}, {prec[i]:.2f}" for i in range(P["carrier_min_alt"], tail + 1)))
    return k, info


def flag_table(S, P):
    """Flags of the enabled filters, in FLAGS order: {name: bool array}."""
    f = {}
    with np.errstate(invalid="ignore", divide="ignore"):
        if P.get("min_mut_reads") is not None:
            f["few_mut_reads"] = S["n_mut_reads"] < P["min_mut_reads"]
        if P.get("max_as_deficit") is not None:
            f["asmd"] = S["as_deficit_median"] > P["max_as_deficit"]
        if P.get("max_clip_median") is not None:
            f["clpm"] = S["clip_median"] > P["max_clip_median"]
        if P.get("min_mut_mapq") is not None:
            f["mut_mapq"] = S["mapq_median"] < P["min_mut_mapq"]
        if P.get("min_pos_median") is not None:
            f["read_end"] = S["pos_median"] < P["min_pos_median"]
        if P.get("min_bq25_frac") is not None:
            f["low_bq"] = S["bq25_frac"] < P["min_bq25_frac"]
        if P.get("strand_min_frac") is not None:
            tot = S["fwd"] + S["rev"]
            minor = np.minimum(S["fwd"], S["rev"]) / np.where(tot > 0, tot, np.nan)
            f["strand"] = (S["n_mut_reads"] >= P["strand_min_reads"]) & (minor < P["strand_min_frac"])
    return f                                # NaN comparisons are False: an untested allele is not flagged


def apply(args):
    """Gather: flags, soft-masked VCF of the PASS alleles, statistics, summary and ledger."""
    P = json.loads(args.params)
    rows = []
    for c in args.chunks:
        with gzip.open(c, "rt") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            rows += [line.rstrip("\n").split("\t") for line in fh]
    m = len(rows)
    S = {k: np.array([np.nan if r[i] == "NA" else float(r[i]) for r in rows]) for i, k in enumerate(header) if k in METRICS}
    keys = [(r[0], int(r[1]), r[2], r[3]) for r in rows]
    if P.get("min_mut_reads") == "auto":
        others = flag_table(S, {**P, "min_mut_reads": None})
        other = np.any(np.column_stack(list(others.values())), axis=1) if others and m else np.zeros(m, bool)
        autosomal = np.array([r[0] not in ("chrX", "chrY", "X", "Y") for r in rows], bool)
        P["min_mut_reads"], info = calibrate_min_mut_reads(S, autosomal, other, P)
        P.update(info)
    F = flag_table(S, P)
    names = list(F)
    Fm = np.column_stack([F[k] for k in names]) if names and m else np.zeros((m, len(names)), bool)
    labels = [";".join(k for k, b in zip(names, row) if b) or "PASS" for row in Fm]
    log.info(f"{m:,} PASS alleles; flags on: {', '.join(names) or 'none'}; PASS {labels.count('PASS'):,}; " +
             ", ".join(f"{k} {int(Fm[:, j].sum()):,}" for j, k in enumerate(names)))

    vcf = VCF(args.vcf)
    for k in names:
        vcf.add_filter_to_header({"ID": k, "Description": FLAGS[k]})
    vcf.add_to_header("##read_filter=<Description=\"Read-level filter of the snv_filter PASS alleles (mutant-read "
                      "alignment, after CaVEMan); settings: " + "; ".join(f"{k}={P[k]}" for k in P) + "\">")
    w = Writer(args.out, vcf, mode="wz")
    ac_pos = []
    i = 0
    for v in vcf:
        if v.FILTER is not None:
            continue
        if i >= m or (v.CHROM, v.POS, v.REF, v.ALT[0]) != keys[i]:
            sys.exit(f"PASS record {i + 1} ({v.CHROM}:{v.POS}) does not match the per-chromosome read metrics")
        ac = v.INFO.get("AC")
        ac = ac[0] if isinstance(ac, tuple) else ac
        ac_pos.append(ac is None or ac > 0)
        v.FILTER = labels[i]
        w.write_record(v)
        i += 1
    w.close()
    vcf.close()
    if i != m:
        sys.exit(f"the VCF has {i} PASS records but the read metrics have {m}")
    if args.settings_out:
        with open(args.settings_out, "w") as fh:
            json.dump(P, fh)

    with gzip.open(args.stats, "wt") as fh:
        fh.write("\t".join(["chrom", "pos", "ref", "alt", "filter"] + METRICS) + "\n")
        for r, lab in zip(rows, labels):
            fh.write("\t".join(r[:4] + [lab] + [r[header.index(k)] for k in METRICS]) + "\n")
    with open(args.summary, "w") as fh:
        fh.write("filter\tn_sites\tn_only_filter\n")
        fh.write(f"total\t{m}\t\nPASS\t{labels.count('PASS')}\t\n")
        for j, k in enumerate(names):
            fh.write(f"{k}\t{int(Fm[:, j].sum())}\t{int((Fm[:, j] & (Fm.sum(axis=1) == 1)).sum())}\n")

    # ledger: PASS alleles with AC > 0 (as counted by snv_filter), each to the first flag it fails
    if args.ledger:
        remaining = np.array(ac_pos, bool)
        with open(args.ledger, "w") as fh:
            for j, k in enumerate(names):
                s = args.ledger_step + j
                fh.write(f"{args.donor}\t{s}\t{k}\tallele\tremoved\t{k}\tsnp\t.\t{int((remaining & Fm[:, j]).sum())}\n")
                remaining &= ~Fm[:, j]
                fh.write(f"{args.donor}\t{s}\t{k}\tallele\tretained\t.\tsnp\t.\t{int(remaining.sum())}\n")
    log.info("done")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("metrics", help="scatter: read metrics of the PASS alleles on one chromosome")
    a.add_argument("--vcf", required=True, help="snv_filter VCF (indexed)")
    a.add_argument("--chrom", required=True)
    a.add_argument("--bams", required=True, help='JSON object {sample: [bam, bai]} with every VCF sample')
    a.add_argument("--sex", required=True, choices=["M", "F"])
    a.add_argument("--params", required=True, help="carrier_min_alt, vaf_present (snv_filter settings), min_read_mapq "
                   "and min_base_qual (read_filter settings), as JSON")
    a.add_argument("--out", required=True, help="read metrics (TSV, gzipped)")
    a.set_defaults(func=metrics)
    b = sub.add_parser("apply", help="gather: flags, VCF, statistics, summary and ledger")
    b.add_argument("--vcf", required=True, help="snv_filter VCF, in the order of --chunks")
    b.add_argument("--chunks", required=True, nargs="+", help="per-chromosome read metrics, in VCF order")
    b.add_argument("--params", required=True, help="read_filter settings, plus carrier_min_alt and vaf_present "
                   "(snv_filter settings) for min_mut_reads: auto, as JSON")
    b.add_argument("--out", required=True, help="soft-masked VCF of the snv_filter PASS alleles (bgzipped)")
    b.add_argument("--stats", required=True, help="per-allele read metrics and flags (TSV, gzipped)")
    b.add_argument("--summary", required=True, help="alleles per flag (TSV)")
    b.add_argument("--settings-out", help="settings as applied, with the donor's min_mut_reads (JSON, optional)")
    b.add_argument("--ledger", help="filter-ledger table to write (optional)")
    b.add_argument("--donor", default=".")
    b.add_argument("--ledger-step", type=int, default=1, help="ledger step number of the first flag")
    b.set_defaults(func=apply)
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, stream=sys.stderr, datefmt="%Y-%m-%d %H:%M:%S",
                        format=f"%(asctime)s read_filter {args.cmd}: %(message)s")
    args.func(args)


if __name__ == "__main__":
    main()
