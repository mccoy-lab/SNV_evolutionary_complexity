#!/usr/bin/env python3
"""
Compare the SNVs of two VCFs, e.g. this pipeline's output (A) against a separately filtered VCF (B)

Alleles: each record's ALTs are split, and an ALT as long as REF is atomized into its single-base changes, so the same
SNV written two ways (C>A, or CGTG>AGTG) matches. Indels, '*' and symbolic ALTs are left out (counted in the summary).
Contig names match with or without 'chr'. Only PASS records are used (FILTER PASS or '.'), as the pipeline's
snv_filter and read_filter VCFs keep failed sites soft-masked in FILTER; --all-records uses every record.

Each SNV is shared, A only, or B only. Features are measured in the VCF the SNV was found in (so a shared SNV has
both A's and B's), from FORMAT fields where present:
  carriers  samples whose genotype contains the ALT
  vaf       ALT reads / all reads (AD), pooled over the carriers
  depth     mean depth (DP, else the sum of AD) over samples with a called genotype
  qual      QUAL
With --fates (the pipeline's filter_stats/<donor>.allele_fates.tsv.gz), each B-only SNV is labelled with the step
that removed it from the pipeline (atomized the same way), 'retained' if the pipeline kept it (A is then not the
pipeline's final output), or 'not in input VCF' if the pipeline never saw it.

Outputs (--out PREFIX):
  PREFIX.sites.tsv.gz   one row per SNV: set, mutation class, context (with --fasta), features in A and B, fate
  PREFIX.summary.tsv    counts per set, per chromosome, per removal step, and of the alleles left out
  PREFIX.pdf            overlap; why B-only SNVs were removed (with --fates); features by set; mutation spectrum
"""

import argparse
import gzip
import logging
import math
import os
import re
import sys
from collections import Counter, defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt                                    # noqa: E402
import matplotlib.ticker                                           # noqa: E402
from matplotlib.backends.backend_pdf import PdfPages               # noqa: E402
from cyvcf2 import VCF                                             # noqa: E402

log = logging.getLogger("compare_vcfs")

SETS = ("shared", "a_only", "b_only")
# categorical slots 1-3 (blue, orange, aqua), one per set, in this fixed order
COLOURS = {"shared": "#2a78d6", "a_only": "#eb6834", "b_only": "#1baf7a"}
INK, INK2, GRID = "#1f1f1e", "#5c5c58", "#e4e3df"
CLASSES = ("C>A", "C>G", "C>T", "T>A", "T>C", "T>G")
COMP = str.maketrans("ACGT", "TGCA")
FEATURES = (("vaf", "VAF of carriers (pooled)", False), ("depth", "Mean depth", False),
            ("carriers", "Carrier samples", False), ("qual", "QUAL", True))


def norm_chrom(c):
    return c[3:] if c.lower().startswith("chr") else c


def chrom_order(c):
    c = norm_chrom(c)
    return (0, int(c)) if c.isdigit() else (1, {"X": 0, "Y": 1, "M": 2, "MT": 2}.get(c.upper(), 3), c)


def snvs(pos, ref, alt):
    """(pos, ref, alt) of each single-base change of an ALT as long as REF; empty for anything else."""
    ref, alt = ref.upper(), alt.upper()
    if len(ref) != len(alt) or not re.fullmatch("[ACGTN]+", alt) or not re.fullmatch("[ACGTN]+", ref):
        return []
    return [(pos + i, r, a) for i, (r, a) in enumerate(zip(ref, alt)) if r != a and r in "ACGT" and a in "ACGT"]


def read_vcf(path, all_records):
    """{key: features} of the SNVs of a VCF, key = (chrom without 'chr', pos, ref, alt), and counts of what was left
    out."""
    out, n, names = {}, Counter(), {}
    vcf = VCF(path, lazy=True)
    fmt_ids = {h["ID"] for h in vcf.header_iter() if h["HeaderType"] == "FORMAT"}
    for v in vcf:
        n["records"] += 1
        if not all_records and v.FILTER not in (None, "PASS", "."):
            n["records not PASS"] += 1
            continue
        gt = v.genotype.array()[:, :-1] if v.genotype is not None else None   # alleles per sample, -1 missing
        ad = v.format("AD") if "AD" in fmt_ids else None
        dp = v.format("DP") if "DP" in fmt_ids else None
        called = (gt >= 0).all(axis=1) if gt is not None else None
        for i, alt in enumerate(v.ALT, 1):
            changes = snvs(v.POS, v.REF, alt)
            if not changes:
                n["ALTs not SNV"] += 1
                continue
            f = {"qual": v.QUAL if v.QUAL is not None else math.nan, "carriers": math.nan, "vaf": math.nan,
                 "depth": math.nan}
            if gt is not None:
                car = (gt == i).any(axis=1)
                f["carriers"] = int(car.sum())
                if ad is not None and ad.shape[1] > i:
                    a = np.where(ad < 0, 0, ad)
                    tot = a[car].sum()
                    f["vaf"] = a[car, i].sum() / tot if tot > 0 else math.nan
                d = None
                if dp is not None:
                    d = dp[:, 0].astype(float)
                elif ad is not None:
                    d = np.where(ad < 0, 0, ad).sum(axis=1).astype(float)
                if d is not None:
                    d = d[called & (d >= 0)]
                    f["depth"] = float(d.mean()) if len(d) else math.nan
            for pos, r, a in changes:
                key = (norm_chrom(v.CHROM), pos, r, a)
                names.setdefault(key[0], v.CHROM)
                if key in out:
                    n["SNVs seen twice (first kept)"] += 1
                    continue
                out[key] = f
                n["SNVs"] += 1
    vcf.close()
    return out, n, names


def read_fates(path, want):
    """For the wanted keys: (step_order, step, status, reason) from an allele_fates table. A key kept or rescued by
    the pipeline is 'retained'; otherwise the removal at the latest step."""
    best = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            for pos, r, a in snvs(int(c[1]), c[3], c[4]):
                key = (norm_chrom(c[0]), pos, r, a)
                if key not in want:
                    continue
                order = int(c[6]) if c[6].lstrip("-").isdigit() else -1
                cand = (order, c[7], c[8], c[9])
                old = best.get(key)
                if old is None or (c[8] != "removed" and old[2] == "removed") or \
                        (c[8] == old[2] == "removed" and order > old[0]):
                    best[key] = cand
    return best


class Fasta:
    """Minimal indexed FASTA reader (needs <fasta>.fai, from samtools faidx)."""

    def __init__(self, path):
        if not os.path.exists(path + ".fai"):
            sys.exit(f"{path}.fai not found; index the FASTA with samtools faidx")
        self.fh = open(path, "rb")
        self.idx = {}
        for line in open(path + ".fai"):
            name, length, offset, lb, lw = line.split("\t")[:5]
            self.idx[name] = (int(length), int(offset), int(lb), int(lw))

    def name(self, chrom):
        for c in (chrom, "chr" + chrom, norm_chrom(chrom)):
            if c in self.idx:
                return c
        return None

    def fetch(self, chrom, start, end):
        """Bases start..end (1-based, inclusive), or '' outside the contig."""
        c = self.name(chrom)
        if c is None:
            return ""
        length, offset, lb, lw = self.idx[c]
        if start < 1 or end > length:
            return ""
        out = []
        for p in range(start - 1, end):
            self.fh.seek(offset + (p // lb) * lw + p % lb)
            out.append(self.fh.read(1).decode())
        return "".join(out).upper()


def mut_class(ref, alt, context=None):
    if ref in "AG":
        ref, alt = ref.translate(COMP), alt.translate(COMP)
        if context:
            context = context.translate(COMP)[::-1]
    cls = f"{ref}>{alt}"
    return cls, (f"{context[0]}[{cls}]{context[2]}" if context and len(context) == 3 else "")


# ---- figures ----

def style(ax, grid="x"):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color(GRID if s == "left" and grid == "x" else INK2)
        ax.spines[s].set_linewidth(0.6)
    ax.tick_params(colors=INK2, labelsize=8, width=0.6, length=3)
    if grid:
        ax.grid(axis=grid, color=GRID, linewidth=0.6)
        ax.set_axisbelow(True)


def title(ax, text, sub=None):
    ax.set_title(text, loc="left", fontsize=10, color=INK, fontweight="bold", pad=18 if sub else 8)
    if sub:
        ax.text(0, 1.02, sub, transform=ax.transAxes, fontsize=8, color=INK2, va="bottom")


def fig_overlap(pdf, sets, labels, names):
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 6), gridspec_kw={"width_ratios": [1, 1.4]})
    tot = sum(len(s) for s in sets.values())
    k = [len(sets[s]) for s in SETS]
    y = np.arange(3)[::-1]
    a1.barh(y, k, color=[COLOURS[s] for s in SETS], height=0.6, edgecolor="white", linewidth=1)
    for yi, ki, s in zip(y, k, SETS):
        a1.text(ki, yi, f"  {ki:,} ({100 * ki / tot:.1f}%)" if tot else "  0", va="center", fontsize=8, color=INK)
    a1.set_yticks(y, [labels[s] for s in SETS], fontsize=9, color=INK)
    a1.set_xlim(0, max(k + [1]) * 1.35)
    a1.set_xlabel("SNVs", fontsize=8, color=INK2)
    style(a1)
    title(a1, "SNVs in each set", f"{tot:,} SNVs in either VCF")

    chroms = sorted({c for s in sets.values() for c, *_ in s}, key=chrom_order)
    left = np.zeros(len(chroms))
    yc = np.arange(len(chroms))[::-1]
    for s in SETS:
        cnt = Counter(c for c, *_ in sets[s])
        w = np.array([cnt[c] for c in chroms], float)
        a2.barh(yc, w, left=left, color=COLOURS[s], height=0.7, edgecolor="white", linewidth=1, label=labels[s])
        left += w
    a2.set_yticks(yc, [names.get(c, c) for c in chroms], fontsize=7, color=INK)
    a2.set_xlabel("SNVs", fontsize=8, color=INK2)
    a2.legend(frameon=False, fontsize=8, loc="lower right", bbox_to_anchor=(1, 1), ncol=3)
    style(a2)
    title(a2, "SNVs per chromosome")
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def fig_fates(pdf, fates, labels):
    cnt = Counter((o, st, status) for o, st, status, _ in fates.values())
    rows = sorted(cnt, key=lambda x: (x[0] < 0, x[0], x[1]))
    fig, ax = plt.subplots(figsize=(9, max(3, 0.32 * len(rows) + 1.5)))
    y = np.arange(len(rows))[::-1]
    k = [cnt[r] for r in rows]
    ax.barh(y, k, color=COLOURS["b_only"], height=0.65, edgecolor="white", linewidth=1)
    for yi, ki in zip(y, k):
        ax.text(ki, yi, f"  {ki:,}", va="center", fontsize=8, color=INK)
    lab = []
    for o, st, status in rows:
        if status == "not_in_input_vcf":
            lab.append("not in the pipeline's input VCF")
        elif status in ("retained", "rescued"):
            lab.append(f"{status} by the pipeline")
        else:
            lab.append(f"{o}. {st}")
    ax.set_yticks(y, lab, fontsize=8, color=INK)
    ax.set_xlim(0, max(k + [1]) * 1.2)
    ax.set_xlabel("SNVs", fontsize=8, color=INK2)
    style(ax)
    title(ax, f"Why the {labels['b_only']} SNVs are not in {labels['a_name']}",
          "Pipeline step that removed each one (first step that fails it), in step order")
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def ecdf(ax, x, **kw):
    x = np.sort(x)
    return ax.step(x, np.arange(1, len(x) + 1) / len(x), where="post", linewidth=2, **kw)[0]


def fig_features(pdf, feats, sets, labels):
    """One cumulative distribution per set and VCF; returns {(feature, set, side): (n, median)} for the summary."""
    fig, axes = plt.subplots(2, 2, figsize=(11, 8.5))
    groups = (("shared", "a", "-"), ("a_only", "a", "-"), ("shared", "b", "--"), ("b_only", "b", "--"))
    stats, handles = {}, {}
    for ax, (f, name, logx) in zip(axes.flat, FEATURES):
        drawn = False
        for s, side, ls in groups:
            x = np.array([feats[side][k][f] for k in sets[s]], float)
            ok = ~np.isnan(x)
            if logx:
                ok &= x > 0
            if ok.sum() == 0:
                continue
            stats[f, s, side] = (int(ok.sum()), float(np.median(x[ok])))
            h = ecdf(ax, x[ok], color=COLOURS[s], linestyle=ls)
            handles.setdefault((s, side), h)
            drawn = True
        if logx and drawn:
            ax.set_xscale("log")
            ax.xaxis.set_major_formatter(matplotlib.ticker.ScalarFormatter())
            ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        if not drawn:
            ax.text(0.5, 0.5, f"no {f} in either VCF", ha="center", va="center", fontsize=8, color=INK2,
                    transform=ax.transAxes)
        if f == "carriers":
            ax.xaxis.set_major_locator(matplotlib.ticker.MaxNLocator(integer=True))
        ax.set_xlabel(name, fontsize=8, color=INK2)
        ax.set_ylabel("Cumulative share of SNVs", fontsize=8, color=INK2)
        ax.set_ylim(0, 1.02)
        style(ax, grid="both")
        title(ax, name)
    keys = [g[:2] for g in groups if g[:2] in handles]
    fig.legend([handles[k] for k in keys], [f"{labels[s]}, measured in {labels[side + '_name']}" for s, side in keys],
               loc="lower center", ncol=len(keys), frameon=False, fontsize=8)
    fig.suptitle("SNV features by set (cumulative distributions; medians in the summary table)",
                 x=0.01, ha="left", fontsize=9, color=INK2)
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    pdf.savefig(fig)
    plt.close(fig)
    return stats


def fig_spectrum(pdf, cls, sets, labels):
    fig, ax = plt.subplots(figsize=(10, 5))
    w = 0.26
    x = np.arange(len(CLASSES))
    for j, s in enumerate(SETS):
        cnt = Counter(cls[k][0] for k in sets[s])
        n = sum(cnt.values())
        share = [cnt[c] / n if n else 0 for c in CLASSES]
        ax.bar(x + (j - 1) * w, share, width=w - 0.02, color=COLOURS[s], label=f"{labels[s]} (n={n:,})")
    ax.set_xticks(x, CLASSES, fontsize=9, color=INK)
    ax.set_ylabel("Share of SNVs in the set", fontsize=8, color=INK2)
    ax.legend(frameon=False, fontsize=8)
    style(ax, grid="y")
    title(ax, "Mutation spectrum (pyrimidine reference)")
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def fig_spectrum96(pdf, cls, sets, labels):
    ctx = [f"{a}[{c}]{b}" for c in CLASSES for a in "ACGT" for b in "ACGT"]
    fig, axes = plt.subplots(3, 1, figsize=(13, 8), sharex=True)
    for ax, s in zip(axes, SETS):
        cnt = Counter(cls[k][1] for k in sets[s] if cls[k][1])
        n = sum(cnt.values())
        ax.bar(np.arange(96), [cnt[c] / n if n else 0 for c in ctx], width=0.8, color=COLOURS[s])
        top = ax.get_ylim()[1]
        for j, c in enumerate(CLASSES):
            ax.axvspan(16 * j - 0.5, 16 * j + 15.5, ymin=0.97, ymax=1, color=GRID, lw=0)
            ax.text(16 * j + 7.5, top * 1.02, c, ha="center", va="bottom", fontsize=8, color=INK)
            if j:
                ax.axvline(16 * j - 0.5, color=GRID, linewidth=0.6)
        ax.set_ylabel("Share", fontsize=8, color=INK2)
        ax.text(0.005, 0.85, f"{labels[s]} (n={n:,})", transform=ax.transAxes, fontsize=8, color=INK)
        style(ax, grid="y")
    axes[-1].set_xticks(np.arange(96), [c[0] + c[2] + c[6] for c in ctx], rotation=90, fontsize=5, color=INK2)
    axes[0].set_title("Trinucleotide spectrum (96 classes; pyrimidine reference)", loc="left", fontsize=10,
                      color=INK, fontweight="bold", pad=22)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def fmt(x):
    if isinstance(x, float):
        return "NA" if math.isnan(x) else f"{x:.6g}"
    return str(x)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--a", required=True, help="VCF A, e.g. the pipeline's phylo/<donor>.grch38.snv_pass.vcf.gz")
    p.add_argument("--b", required=True, help="VCF B, e.g. a separately filtered VCF")
    p.add_argument("--label-a", default="pipeline", help="name of A in the figures (default: pipeline)")
    p.add_argument("--label-b", default="comparison", help="name of B in the figures (default: comparison)")
    p.add_argument("--fates", help="the pipeline's filter_stats/<donor>.allele_fates.tsv.gz, to explain B-only SNVs")
    p.add_argument("--fasta", help="reference FASTA with a .fai index, for the 96-class spectrum")
    p.add_argument("--all-records", action="store_true", help="use every record, not only FILTER PASS or '.'")
    p.add_argument("--out", required=True, help="output prefix")
    args = p.parse_args()
    logging.basicConfig(level=logging.INFO, stream=sys.stderr, format="%(asctime)s compare_vcfs: %(message)s",
                        datefmt="%Y-%m-%d %H:%M:%S")
    if os.path.dirname(args.out):
        os.makedirs(os.path.dirname(args.out), exist_ok=True)

    fa, na, names = read_vcf(args.a, args.all_records)
    fb, nb, names_b = read_vcf(args.b, args.all_records)
    for k, v in names_b.items():
        names.setdefault(k, v)
    log.info(f"A: {len(fa):,} SNVs ({args.a}); B: {len(fb):,} SNVs ({args.b})")
    sets = {"shared": fa.keys() & fb.keys(), "a_only": fa.keys() - fb.keys(), "b_only": fb.keys() - fa.keys()}
    sets = {s: sorted(k, key=lambda x: (chrom_order(x[0]), x[1], x[2], x[3])) for s, k in sets.items()}
    labels = {"shared": "shared", "a_only": f"{args.label_a} only", "b_only": f"{args.label_b} only",
              "a_name": args.label_a, "b_name": args.label_b}
    log.info(", ".join(f"{labels[s]} {len(sets[s]):,}" for s in SETS))

    fates = {}
    if args.fates:
        want = set(sets["b_only"])
        fates = read_fates(args.fates, want)
        for k in want - fates.keys():
            fates[k] = (-1, "not_in_input_vcf", "not_in_input_vcf", ".")
        log.info(f"fates: {sum(v[2] == 'removed' for v in fates.values()):,} B-only SNVs removed by the pipeline")

    fasta = Fasta(args.fasta) if args.fasta else None
    cls, mismatch = {}, 0
    for k in (k for s in SETS for k in sets[s]):
        context = None
        if fasta:
            context = fasta.fetch(names.get(k[0], k[0]), k[1] - 1, k[1] + 1)
            if len(context) == 3 and context[1] != k[2]:
                mismatch += 1
                context = None
        cls[k] = mut_class(k[2], k[3], context)
    if mismatch:
        log.warning(f"{mismatch:,} SNVs whose REF does not match the FASTA (another reference build?) have no context")

    # ---- tables ----
    cols = ["chrom", "pos", "ref", "alt", "set", "class", "context"] + \
        [f"{side}_{f}" for side in ("a", "b") for f, *_ in FEATURES] + ["fate_step_order", "fate_step", "fate_status",
                                                                         "fate_reason"]
    with gzip.open(args.out + ".sites.tsv.gz", "wt") as fh:
        fh.write("\t".join(cols) + "\n")
        for s in SETS:
            for k in sets[s]:
                fate = fates.get(k, ("", "", "", ""))
                row = [names.get(k[0], k[0]), k[1], k[2], k[3], s, *cls[k]]
                row += [fa[k][f] if k in fa else math.nan for f, *_ in FEATURES]
                row += [fb[k][f] if k in fb else math.nan for f, *_ in FEATURES]
                row += list(fate)
                fh.write("\t".join(fmt(x) if x != "" else "." for x in row) + "\n")
    # ---- figures ----
    with PdfPages(args.out + ".pdf") as pdf:
        fig_overlap(pdf, sets, labels, names)
        if fates:
            fig_fates(pdf, fates, labels)
        feat_stats = fig_features(pdf, {"a": fa, "b": fb}, sets, labels)
        fig_spectrum(pdf, cls, sets, labels)
        if fasta:
            fig_spectrum96(pdf, cls, sets, labels)
    with open(args.out + ".summary.tsv", "w") as fh:
        fh.write("section\tkey\tvalue\n")
        fh.write(f"input\tA\t{args.a}\ninput\tB\t{args.b}\n")
        for side, n in (("A", na), ("B", nb)):
            for k, v in n.items():
                fh.write(f"{side}\t{k}\t{v}\n")
        for s in SETS:
            fh.write(f"set\t{s}\t{len(sets[s])}\n")
        for s in SETS:
            for c, v in sorted(Counter(k[0] for k in sets[s]).items(), key=lambda x: chrom_order(x[0])):
                fh.write(f"chrom:{s}\t{names.get(c, c)}\t{v}\n")
        for (o, st, status), v in sorted(Counter(x[:3] for x in fates.values()).items()):
            fh.write(f"b_only_fate\t{o}:{st}:{status}\t{v}\n")
        for (f, st, side), (n, med) in feat_stats.items():
            fh.write(f"median_{f}\t{st}_in_{side.upper()}\t{med:.6g} (n={n})\n")

    log.info(f"wrote {args.out}.sites.tsv.gz, {args.out}.summary.tsv, {args.out}.pdf")


if __name__ == "__main__":
    main()
