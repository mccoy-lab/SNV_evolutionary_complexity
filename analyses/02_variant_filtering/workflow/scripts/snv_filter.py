#!/usr/bin/env python3
"""
Site-wise SNV filter combining SomaticFilterAmalgam.R (mccoy-lab/shortTL_hematopoiesis) and Sequoia
(Coorens et al. 2024, build_phylogeny.R), with pGermlinePoly scores and the 1KGP panel of normals (config['resources']['tgp_pon_url']).

Input: a biallelic SNV VCF (multiallelic sites split) carrying pGermlinePoly's INFO fields and an INFO/PON flag.
Every site is kept; failed filters are written to FILTER (soft mask), and the statistics behind them to a TSV.

Runs in two steps so the per-site work can be split across chromosomes:
  stats  (one job per chromosome) per-site statistics and raw p-values, saved as .npz
  apply  (one job per donor) Benjamini-Hochberg over every site of the donor (germline,
         alt_in_noncarriers), then the flags, soft-masked VCF, statistics TSV, summary and ledger.
The other filters use only their own site. The results equal those of a single run over all sites.

Per clone: NV = alt reads (AD), NR = depth (DP, or ref + alt reads where DP is missing), VAF = NV / NR.
Missing clones (no genotype, including the CNA-masked clones, or no reads) are left out of every test except
the depth filter and counted by the missing-data filter. As in Sequoia, the mean depth counts every clone that
is not CNA-masked (Sequoia's --cnv_samples), with no reads counted as depth 0. In males, chrX and chrY outside the pseudoautosomal regions are
hemizygous: the expected VAF is 0.95, depth bounds are halved and VAF thresholds doubled (as in Sequoia).

Filters (FILTER IDs):
  depth             mean NR over clones not CNA-masked (no reads = 0) <= min_depth or >= max_depth (Sequoia
                    min_cov/max_cov)
  germline          pooled VAF over non-missing clones not significantly below 0.5 (one-sided exact binomial;
                    BH across sites; flagged when log10(q) >= germline_log10q) (Sequoia, Amalgam)
  pgp_germline      pGermlinePoly posterior probability of germline polymorphism > pgp_germline
  bb_artifact       pGermlinePoly beta-binomial rho <= max_rho, at sites with alt reads in >= 2 clones (Sequoia)
  uninformative     no carrier, or every non-missing clone is a carrier (Amalgam low_het_var)
  low_vaf           pooled VAF over clones with >= low_vaf_min_alt alt reads significantly below 0.5 (one-sided
                    exact binomial, raw p <= low_vaf_p, no multiple-testing correction) (Sequoia
                    low_vaf_in_pos_samples); sites with no such clone are not tested
  alt_in_noncarriers alt reads among non-carriers above an error rate of noncarrier_error x their depth
                    (one-sided Poisson; BH q < noncarrier_q) (Amalgam high_alt_in_ref)
  missing           share of clones missing >= max_missing (Amalgam missing_data)
  min_informative   fewer than min_informative non-missing clones
  low_gq            median GQ < min_gq over non-missing clones with reads, or over carriers (Amalgam lowGQ)
  pon               site and allele in the 1KGP panel of normals
Carrier: NV >= carrier_min_alt and VAF >= vaf_present. Non-carrier: VAF < vaf_absent.

Per-clone sensitivity (Mitchell et al. 2022, Supplementary Methods): the share of heterozygous germline SNVs
for which a clone is called a carrier, by the same carrier rule as somatic SNVs. 
"""

import argparse
import gzip
import json
import logging
import math
import re
import sys
import time

import numpy as np
from cyvcf2 import VCF, Writer
from scipy.stats import binom, poisson

FILTERS = {
    "depth": "Mean depth over non-missing clones outside the depth bounds",
    "germline": "Pooled VAF not significantly below that of a germline variant (exact binomial, BH)",
    "pgp_germline": "pGermlinePoly posterior probability of germline polymorphism above the threshold",
    "bb_artifact": "Beta-binomial overdispersion (pGermlinePoly rhobeta) at or below the threshold at a shared site",
    "uninformative": "No carrier clone, or every non-missing clone is a carrier",
    "low_vaf": "Pooled VAF of alt-supporting clones significantly and substantially below that of a clonal variant",
    "alt_in_noncarriers": "Excess alt reads among non-carrier clones (Poisson, BH)",
    "missing": "Too many clones with missing genotypes (including CNA-masked clones)",
    "min_informative": "Too few non-missing clones",
    "low_gq": "Low median GQ over clones with reads or over carriers",
    "pon": "Site and allele present in the 1000 Genomes panel of normals",
}

log = logging.getLogger("snv_filter")


class Progress:
    """Logs a progress line at most every `interval` seconds: done, share of the expected total, rate, ETA."""

    def __init__(self, what, total=None, interval=60.0):
        self.what, self.total, self.interval = what, total or None, interval
        self.start = self.last = time.monotonic()
        self.done = 0

    def tick(self, where=""):
        self.done += 1
        now = time.monotonic()
        if now - self.last >= self.interval:
            self.last = now
            self.report(where)

    def report(self, where="", final=False):
        el = time.monotonic() - self.start
        rate = self.done / el if el > 0 else float("nan")
        msg = f"{self.what}: {self.done:,}"
        if self.total:
            msg += f" / {self.total:,} ({100 * self.done / self.total:.1f}%)"
        msg += f", {rate:,.0f}/s, {fmt_time(el)} elapsed"
        if self.total and not final and rate > 0:
            msg += f", ~{fmt_time(max(self.total - self.done, 0) / rate)} left"
        if where:
            msg += f", at {where}"
        log.info(msg + (" (done)" if final else ""))


def fmt_time(sec):
    sec = int(sec)
    return f"{sec // 3600}h{sec // 60 % 60:02d}m" if sec >= 3600 else f"{sec // 60}m{sec % 60:02d}s"


# hg38 pseudoautosomal regions (1-based, inclusive - from GRC)
PAR = {"chrX": [(10001, 2781479), (155701383, 156030895)], "chrY": [(10001, 2781479), (56887903, 57217415)]}


def bh(p):
    """Benjamini-Hochberg q-values; NaN p-values (untested sites) stay NaN and are not counted."""
    q = np.full(p.shape, np.nan)
    ok = ~np.isnan(p)
    m = ok.sum()
    if m == 0:
        return q
    pv = p[ok]
    order = np.argsort(pv)
    ranked = pv[order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(m)
    out[order] = np.minimum(ranked, 1.0)
    q[ok] = out
    return q


def hemizygous(chrom, pos, male):
    if not male or chrom not in PAR:
        return False
    return not any(s <= pos <= e for s, e in PAR[chrom])


AUTOSOME = re.compile(r"^(chr)?\d+$")

# filters that use only their own site's values (no BH), so the sensitivity truth set can apply them per site
SITE_FILTERS = ("depth", "missing", "min_informative", "low_gq")
SENS_STATES = ("called", "noncarrier_reads", "no_reads", "cna_masked")   # per-clone outcome at a truth site


def site_flags(P, mean_depth, dp_scale, n_missing, n_clones, n_informative, median_gq, median_gq_carriers):
    """The SITE_FILTERS flags; works on one site (scalars) or on arrays of sites."""
    a = lambda x: np.asarray(x, float)
    mean_depth, dp_scale, n_missing, n_clones = a(mean_depth), a(dp_scale), a(n_missing), a(n_clones)
    return {
        "depth": ~((mean_depth > P["min_depth"] * dp_scale) & (mean_depth < P["max_depth"] * dp_scale)),
        "missing": n_missing / np.maximum(n_clones, 1) >= P["max_missing"],
        "min_informative": a(n_informative) < P["min_informative"],
        "low_gq": (a(median_gq) < P["min_gq"]) | (a(median_gq_carriers) < P["min_gq"]),
    }


def int_field(v, name, n):
    """FORMAT integer field as float array (n, k), NaN where missing."""
    a = v.format(name)
    if a is None:
        return np.full((n, 1), np.nan)
    a = a.astype(float)
    a[a <= -2147483647] = np.nan  # cyvcf2 missing / vector-end sentinels
    return a


def collect(vcf_path, P, male, cna_path, expected=None, interval=60.0):
    """Pass 1 over one VCF (e.g. one chromosome): per-site statistics and raw p-values, no flags."""
    vcf = VCF(vcf_path)
    n = len(vcf.samples)
    samples = list(vcf.samples)
    rows = []
    ac_pos = []                                # INFO/AC > 0 (alleles left with no carrier by the CNA mask: AC = 0)
    gt_state = []                              # per clone: 0 called, 1 missing (no-call), 2 missing (CNA-masked)
    cna = {}                                   # chrom -> [(start, end, sample index)], BED start 0-based
    if cna_path:
        col = {s: i for i, s in enumerate(samples)}
        with open(cna_path) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) >= 4 and f[3] in col:
                    cna.setdefault(f[0], []).append((int(f[1]), int(f[2]), col[f[3]]))
    # sensitivity truth sites: per clone, counts of each SENS_STATES outcome and the summed depth (not CNA-masked)
    sens_lo, sens_hi = P["sensitivity_vaf"]
    sens_filters = list(P["sensitivity_filters"])
    if set(sens_filters) - set(SITE_FILTERS):
        sys.exit(f"sensitivity_filters must be among {', '.join(SITE_FILTERS)}: {sens_filters}")
    sens = {k: np.zeros(n, np.int64) for k in SENS_STATES}
    sens_depth = np.zeros(n)
    n_truth = 0
    log.info(f"per-site statistics: {vcf_path}, {n} clones, sex {'M' if male else 'F'}, "
             f"{sum(map(len, cna.values()))} CNA mask regions, ~{expected or '?'} sites expected")
    prog = Progress("sites", expected, interval)
    for v in vcf:
        prog.tick(f"{v.CHROM}:{v.POS}")
        if not v.is_snp or len(v.ALT) != 1:
            sys.exit(f"{v.CHROM}:{v.POS} {v.REF}>{','.join(v.ALT)} is not a biallelic SNV")
        hemi = hemizygous(v.CHROM, v.POS, male)
        p0 = 0.95 if hemi else 0.5             # expected VAF of a germline or clonal variant
        vaf_scale = 2.0 if hemi else 1.0       # VAF thresholds doubled when hemizygous (Sequoia)
        dp_scale = 0.5 if hemi else 1.0        # depth bounds halved when hemizygous (Sequoia)

        ad = int_field(v, "AD", n)
        ref_reads = ad[:, 0]
        nv = ad[:, 1] if ad.shape[1] > 1 else np.full(n, np.nan)
        dp = int_field(v, "DP", n)[:, 0]
        nr = np.where(np.isnan(dp), ref_reads + nv, dp)
        nr = np.fmax(nr, nv)                   # DP can be below the AD sum
        gq = int_field(v, "GQ", n)[:, 0]

        # missing: no genotype (CNA-masked or not called), or no reads
        called = v.gt_types != 2               # 2 = UNKNOWN
        ok = called & ~np.isnan(nv) & ~np.isnan(nr) & (nr > 0)
        n_ok = int(ok.sum())
        NV, NR = nv[ok], nr[ok]
        VAF = NV / NR


        # pooled germline test over non-missing clones
        x, tot = NV.sum(), NR.sum()
        germ_p = binom.cdf(x, tot, p0) if tot > 0 else np.nan

        # carriers / non-carriers
        carrier = (NV >= P["carrier_min_alt"]) & (VAF >= P["vaf_present"] * vaf_scale)
        noncarrier = VAF < P["vaf_absent"] * vaf_scale
        n_car, n_non = int(carrier.sum()), int(noncarrier.sum())

        # low VAF among clones with alt support (defined by reads, not VAF, so the pooled VAF is not biased upward)
        pos = NV >= P["low_vaf_min_alt"]
        if pos.any():
            lx, ln = NV[pos].sum(), NR[pos].sum()
            low_vaf, low_p = lx / ln, binom.cdf(lx, ln, p0)
        else:
            low_vaf = low_p = np.nan

        # alt reads among non-carriers vs the error rate
        nx, nn = NV[noncarrier].sum(), NR[noncarrier].sum()
        nexp = P["noncarrier_error"] * nn
        non_p = poisson.sf(nx - 1, nexp) if nx > 0 and nexp > 0 else np.nan

        gq_ok = gq[ok]
        med_gq = np.nanmedian(gq_ok) if np.any(~np.isnan(gq_ok)) else np.nan
        gq_car = gq_ok[carrier]
        med_gq_car = np.nanmedian(gq_car) if np.any(~np.isnan(gq_car)) else np.nan

        ac = v.INFO.get("AC")
        ac = ac[0] if isinstance(ac, tuple) else ac
        ac_pos.append(ac is None or ac > 0)
        if cna_path:
            in_cna = np.zeros(n, bool)
            for s, e, i in cna.get(v.CHROM, ()):
                if s < v.POS <= e:
                    in_cna[i] = True
        else:
            in_cna = np.isnan(dp)
        # mean depth over clones not CNA-masked, clones with no reads or no depth counted as 0 (Sequoia)
        depth_clones = ~in_cna
        mean_depth = np.nan_to_num(nr[depth_clones], nan=0.0).mean() if depth_clones.any() else np.nan
        gt_state.append(np.where(called, 0, np.where(in_cna, 2, 1)).astype(np.int8))

        # sensitivity: a truth site is chosen from per-site values only, then each clone's outcome is counted
        pooled_vaf = x / tot if tot > 0 else np.nan
        if (AUTOSOME.match(v.CHROM) and sens_lo <= pooled_vaf <= sens_hi and not any(
                site_flags(P, mean_depth, dp_scale, n - n_ok, n, n_ok, med_gq, med_gq_car)[k] for k in sens_filters)):
            n_truth += 1
            car_all = np.zeros(n, bool)
            car_all[np.flatnonzero(ok)[carrier]] = True
            sens["cna_masked"] += in_cna
            sens["called"] += car_all & ~in_cna
            sens["noncarrier_reads"] += ok & ~car_all & ~in_cna
            sens["no_reads"] += ~ok & ~in_cna
            sens_depth += np.where(in_cna, 0.0, np.nan_to_num(nr, nan=0.0))

        pp = v.INFO.get("ppGermlinePoly")
        rho = v.INFO.get("rhobeta")
        rows.append((
            v.CHROM, v.POS, v.REF, v.ALT[0], hemi, n, n - n_ok, n_ok, mean_depth, dp_scale,
            x / tot if tot > 0 else np.nan, germ_p,
            math.exp(pp) if pp is not None and not math.isnan(pp) else np.nan,
            rho if rho is not None else np.nan, int((NV > 0).sum()),
            n_car, n_non, int(pos.sum()), low_vaf, low_p, vaf_scale,
            nx, nexp, non_p, med_gq, med_gq_car, bool(v.INFO.get("PON")),
        ))
    vcf.close()
    prog.report(final=True)

    cols = ["chrom", "pos", "ref", "alt", "hemizygous", "n_clones", "n_missing", "n_informative", "mean_depth",
            "dp_scale", "pooled_vaf", "germline_p", "pgp_germline_prob", "rhobeta", "n_alt_clones", "n_carriers",
            "n_noncarriers", "n_low_vaf_clones", "low_vaf", "low_vaf_p", "vaf_scale", "noncarrier_alt",
            "noncarrier_expected", "noncarrier_p", "median_gq", "median_gq_carriers", "pon"]
    S = {c: np.array([r[i] for r in rows]) for i, c in enumerate(cols)}
    S["ac_pos"] = np.array(ac_pos, bool)
    S["gt_state"] = np.vstack(gt_state) if rows else np.zeros((0, n), np.int8)
    S["samples"] = np.array(samples)
    for k in SENS_STATES:
        S[f"sens_{k}"] = sens[k]
    S["sens_depth"] = sens_depth
    S["sens_n_truth"] = np.array(n_truth)
    log.info(f"sensitivity truth sites: {n_truth:,}")
    return S


def stats(args):
    """Scatter: per-site statistics for one chromosome, saved exactly (npz) for the gather."""
    S = collect(args.vcf, json.loads(args.params), args.sex == "M", args.cna_mask, args.expected, args.log_interval)
    with open(args.out, "wb") as fh:
        np.savez_compressed(fh, **S)
    log.info(f"wrote {args.out}")


def write_sensitivity(path, chunks, samples):
    """Per-clone sensitivity over the truth sites of every chromosome (see the module docstring)."""
    n = len(samples)
    tot = {k: sum((c[f"sens_{k}"] for c in chunks), np.zeros(n, np.int64)) for k in SENS_STATES}
    depth = sum((c["sens_depth"] for c in chunks), np.zeros(n))
    n_truth = int(sum(int(c["sens_n_truth"]) for c in chunks))
    assessed = n_truth - tot["cna_masked"]
    ratio = lambda a, b: f"{a / b:.6g}" if b > 0 else "NA"
    with open(path, "w") as fh:
        fh.write("sample\tn_truth_sites\tn_assessed\t" + "\t".join(f"n_{k}" for k in SENS_STATES) +
                 "\tmean_depth\tsensitivity\tsensitivity_incl_masked\n")
        for i, s in enumerate(samples):
            fh.write("\t".join([s, str(n_truth), str(int(assessed[i]))] + [str(int(tot[k][i])) for k in SENS_STATES] +
                               [ratio(depth[i], assessed[i]), ratio(tot["called"][i], assessed[i]),
                                ratio(tot["called"][i], n_truth)]) + "\n")
    sv = tot["called"][assessed > 0] / assessed[assessed > 0]
    log.info(f"sensitivity: {n_truth:,} truth sites" + (
        f"; per clone median {np.median(sv):.3f}, range {sv.min():.3f}-{sv.max():.3f}" if len(sv) else ""))
    log.info(f"wrote {path}")


def apply(args):
    """Gather: BH over every site of the donor, flags, soft-masked VCF, statistics, summary and ledger."""
    P = json.loads(args.params)
    chunks = []
    for c in args.chunks:
        chunks.append(dict(np.load(c)))
        log.info(f"loaded {c}: {len(chunks[-1]['pos']):,} sites")
    samples = list(chunks[0]["samples"]) if chunks else []
    if any(list(c["samples"]) != samples for c in chunks):
        sys.exit("chunks disagree on the sample order")
    full = [c for c in chunks if len(c["pos"])]
    cols = [k for k in chunks[0] if k not in ("samples", "ac_pos", "gt_state") and not k.startswith("sens_")] \
        if chunks else []
    m = sum(len(c["pos"]) for c in full)
    S = {c: np.concatenate([x[c] for x in full]) if full else np.array([]) for c in cols}
    ac_pos = np.concatenate([x["ac_pos"] for x in full]) if full else np.array([], bool)
    G = np.vstack([x["gt_state"] for x in full]) if full else np.zeros((0, len(samples)), np.int8)
    f = lambda c: S[c].astype(float) if m else np.array([])
    log.info(f"{m:,} sites from {len(chunks)} chromosomes, {len(samples)} clones")

    germ_q, non_q = bh(f("germline_p")), bh(f("noncarrier_p"))
    with np.errstate(divide="ignore", invalid="ignore"):
        germ_log10q = np.log10(germ_q)
    log.info("Benjamini-Hochberg over all sites: " + ", ".join(
        f"{k} {int((~np.isnan(q)).sum()):,} tested" for k, q in
        (("germline", germ_q), ("alt_in_noncarriers", non_q))))
    site = site_flags(P, f("mean_depth"), f("dp_scale"), f("n_missing"), f("n_clones"), f("n_informative"),
                      f("median_gq"), f("median_gq_carriers"))
    flags = {
        "depth": site["depth"],
        "germline": ~(germ_log10q < P["germline_log10q"]),          # untested (no reads) is flagged too
        "pgp_germline": f("pgp_germline_prob") > P["pgp_germline"],
        "bb_artifact": (f("rhobeta") <= P["max_rho"]) & (f("n_alt_clones") >= 2),
        "uninformative": (f("n_carriers") == 0) | (f("n_carriers") == f("n_informative")),
        "low_vaf": f("low_vaf_p") <= P["low_vaf_p"],                 # raw p, as in Sequoia
        "alt_in_noncarriers": non_q < P["noncarrier_q"],
        "missing": site["missing"],
        "min_informative": site["min_informative"],
        "low_gq": site["low_gq"],
        "pon": S["pon"].astype(bool) if m else np.array([], bool),
    }
    names = list(FILTERS)
    F = np.column_stack([flags[k] for k in names]) if m else np.zeros((0, len(names)), bool)
    labels = [";".join(k for k, b in zip(names, row) if b) or "PASS" for row in F]
    log.info(f"flags: PASS {sum(l == 'PASS' for l in labels):,}; " +
             ", ".join(f"{k} {int(F[:, j].sum()):,}" for j, k in enumerate(names)))

    # ---- pass 2: soft-masked VCF ----
    vcf = VCF(args.vcf)
    for k, d in FILTERS.items():
        vcf.add_filter_to_header({"ID": k, "Description": d})
    vcf.add_to_header("##snv_filter=<Description=\"Site-wise SNV filter (SomaticFilterAmalgam.R + Sequoia + "
                      "pGermlinePoly + 1KGP PON); settings: " + "; ".join(f"{k}={P[k]}" for k in P) + "\">")
    w = Writer(args.out, vcf, mode="wz")
    log.info(f"writing {args.out}")
    prog = Progress("VCF records", m, args.log_interval)
    i = -1
    for i, v in enumerate(vcf):
        prog.tick(f"{v.CHROM}:{v.POS}")
        if i >= m or (v.CHROM, v.POS, v.ALT[0]) != (S["chrom"][i], S["pos"][i], S["alt"][i]):
            sys.exit(f"VCF record {i + 1} ({v.CHROM}:{v.POS}) does not match the per-chromosome statistics")
        v.FILTER = labels[i]
        w.write_record(v)
    w.close()
    vcf.close()
    if i + 1 != m:
        sys.exit(f"the VCF has {i + 1} records but the per-chromosome statistics have {m}")
    prog.report(final=True)

    # ---- statistics and summary ----
    extra = {"germline_q": germ_q, "noncarrier_q": non_q}
    out_cols = [c for c in cols if c not in ("dp_scale", "vaf_scale")]
    log.info(f"writing {args.stats}")
    prog = Progress("statistics rows", m, args.log_interval)
    with gzip.open(args.stats, "wt") as fh:
        fh.write("\t".join(out_cols[:4] + ["filter"] + out_cols[4:] + list(extra)) + "\n")
        for i in range(m):
            prog.tick()
            vals = [S[c][i] for c in out_cols] + [extra[k][i] for k in extra]
            vals = [("NA" if isinstance(x, float) and math.isnan(x) else
                     f"{x:.6g}" if isinstance(x, (float, np.floating)) else
                     str(int(x)) if isinstance(x, (bool, np.bool_)) else str(x)) for x in vals]
            fh.write("\t".join(vals[:4] + [labels[i]] + vals[4:]) + "\n")
    prog.report(final=True)
    with open(args.summary, "w") as fh:
        fh.write("filter\tn_sites\tn_only_filter\n")
        fh.write(f"total\t{m}\t\n")
        fh.write(f"PASS\t{sum(l == 'PASS' for l in labels)}\t\n")
        for j, k in enumerate(names):
            only = int((F[:, j] & (F.sum(axis=1) == 1)).sum()) if m else 0
            fh.write(f"{k}\t{int(F[:, j].sum()) if m else 0}\t{only}\n")

    # ---- per-clone sensitivity ----
    if args.sensitivity:
        write_sensitivity(args.sensitivity, chunks, samples)

    # ---- filter ledger ----
    # Alleles with AC > 0 (the CNA mask's are attributed there) are assigned to the first flag they fail.
    # Then annotate each clone's genotypes: called, missing inside its CNA mask regions (CNA-masked), or otherwise missing (caller no-call).
    if args.ledger:
        d, s0 = args.donor, args.ledger_step
        remaining = ac_pos.copy()
        with open(args.ledger, "w") as fh:
            for j, k in enumerate(names):
                fh.write(f"{d}\t{s0 + j}\t{k}\tallele\tremoved\t{k}\tsnp\t.\t{int((remaining & F[:, j]).sum())}\n")
                remaining &= ~F[:, j]
                fh.write(f"{d}\t{s0 + j}\t{k}\tallele\tretained\t.\tsnp\t.\t{int(remaining.sum())}\n")
            step = s0 + len(names)
            Gp = G[remaining]
            for i, smp in enumerate(samples):
                for code, status, reason in ((0, "retained", "called"), (2, "masked", "cna_mask"), (1, "missing", "no_call")):
                    fh.write(f"{d}\t{step}\tpass_sites\tgenotype\t{status}\t{reason}\t.\t{smp}\t{int((Gp[:, i] == code).sum())}\n")
        log.info(f"wrote {args.ledger}")
    log.info("done")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("stats", help="scatter: per-site statistics for one chromosome")
    a.add_argument("--vcf", required=True, help="the chromosome's SNVs, annotated with INFO/PON")
    a.add_argument("--out", required=True, help="per-site statistics (.npz)")
    a.add_argument("--sex", required=True, choices=["M", "F"])
    a.add_argument("--params", required=True, help="snv_filter settings as a JSON object")
    a.add_argument("--cna-mask", help="CNA mask BED (chrom, start, end, sample, level) used by the CNA-mask step; "
                   "for the ledger, missing genotypes inside a clone's regions count as CNA-masked, others as no-calls "
                   "(without it: missing DP counts as CNA-masked)")
    a.add_argument("--expected", type=int, help="number of sites expected, for the progress percentage and ETA")
    a.set_defaults(func=stats)
    b = sub.add_parser("apply", help="gather: BH over all sites, flags, VCF, statistics, summary and ledger")
    b.add_argument("--vcf", required=True, help="every site of the donor, in the order of --chunks")
    b.add_argument("--chunks", required=True, nargs="+", help="per-chromosome statistics from 'stats', in VCF order")
    b.add_argument("--out", required=True, help="soft-masked VCF (bgzipped)")
    b.add_argument("--stats", required=True, help="per-site statistics (TSV, gzipped)")
    b.add_argument("--summary", required=True, help="sites per filter (TSV)")
    b.add_argument("--params", required=True, help="snv_filter settings as a JSON object")
    b.add_argument("--sensitivity", help="per-clone sensitivity on heterozygous germline SNVs (TSV, optional)")
    b.add_argument("--ledger", help="filter-ledger table to write (optional)")
    b.add_argument("--donor", default=".", help="donor name for the ledger")
    b.add_argument("--ledger-step", type=int, default=8, help="ledger step number of the first flag")
    b.set_defaults(func=apply)
    for p in (a, b):
        p.add_argument("--log-interval", type=float, default=60.0, help="seconds between progress lines (default 60)")
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, stream=sys.stderr, datefmt="%Y-%m-%d %H:%M:%S",
                        format=f"%(asctime)s snv_filter {args.cmd}: %(message)s")
    args.func(args)


if __name__ == "__main__":
    main()
