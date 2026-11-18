"""Per-clone QC summary and a neighbour-joining tree, to spot outlier clones.

One VCF per run (a pipeline stage): the read_filter VCF (all clones that passed coverage, before clonality; its PASS
records are counted) or the phylogeny VCF (clonal clones only). Per clone:

  SNVs        carriers (the snv_filter rule: alt reads >= carrier_min_alt and VAF >= vaf_present, doubled at
              hemizygous sites), split into private (the only carrier) and shared; missing genotypes; median depth
              and the mean VAF of private and of shared SNVs (autosomes; low-depth VAFs are too discrete for a median)
  nearest     the closest other clone on the tree distances; a clone sequenced twice, or two libraries from one
              colony, shows as a pair with a short distance and few private SNVs each
  read level  read_filter stage only, with --read-metrics: over the clone's private alleles tested by the read filter
              (any FILTER), the share removed, removed per flag, on one strand only, and the median mutant reads
  other steps coverage (mosdepth), snv_filter sensitivity (share of heterozygous germline truth SNVs the clone is
              called a carrier of), ASCAT fit and clonality (major component), joined by clone name; clones absent
              from the VCF keep these columns and are not scored

Each scored metric gets a z-score within the donor, over the clones in the VCF

Tree: Hamming distance between clones' carrier calls at SNVs with >= tree_min_carriers carriers, over the sites both
clones have a genotype, scaled to the number of sites; rooted on an all-reference germline. NJ (Biopython).
"""
import argparse
import csv
import gzip
import json
import math
import sys

import numpy as np
from cyvcf2 import VCF

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from Bio import Phylo
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

PAR = {"chrX": [(10001, 2781479), (155701383, 156030895)], "chrY": [(10001, 2781479), (56887903, 57217415)]}
SEX_CHROMS = {"chrX", "chrY", "X", "Y"}
AUTOSOMES = {f"{p}{i}" for p in ("chr", "") for i in range(1, 23)}
ROOT = "germline"
DP_MAX = 2000          # depth histogram cap

OUTLIER = "#c2410c"
POINT = "#6b7280"
INK = "#1f2937"

# scored metrics: column, panel title, log10(x + 1) scale, floor on the robust SD (on that scale)
SCORED = [
    ("n_private", "Private SNVs", True, 0.05),
    ("private_burden_vs_depth", "Private SNVs vs depth (log10 residual)", False, 0.05),
    ("private_frac", "Private / all carried SNVs", False, 0.02),
    ("n_shared", "Shared SNVs carried", True, 0.05),
    ("nearest_dist", "Distance to the nearest clone (SNVs)", True, 0.05),
    ("missing_frac", "Missing genotypes", False, 0.005),
    ("median_depth", "Median depth at SNVs", False, 1.0),
    ("sensitivity", "Sensitivity (germline het truth SNVs)", False, 0.02),
    ("private_vaf_mean", "Mean VAF, private SNVs", False, 0.02),
    ("shared_vaf_mean", "Mean VAF, shared SNVs", False, 0.02),
    ("rf_private_removed_frac", "Private alleles removed by read filter", False, 0.02),
    ("rf_private_one_strand_frac", "Private alleles, mutant reads on one strand", False, 0.02),
    ("cov_mean_depth", "Mean depth (mosdepth)", False, 1.0),
    ("ascat_goodness_of_fit", "ASCAT goodness of fit", False, 1.0),
    ("ascat_purity", "ASCAT purity", False, 0.02),
    ("clon_major_vaf", "Clonality: major component VAF", False, 0.02),
]


def hemizygous(chrom, pos, male):
    if not male or chrom not in SEX_CHROMS:
        return False
    c = chrom if chrom.startswith("chr") else "chr" + chrom
    return not any(a <= pos <= b for a, b in PAR.get(c, []))


def fmt_int(v, name, n):
    a = v.format(name)
    if a is None:
        return np.full((n, 1), np.nan)
    a = a.astype(float)
    a[a <= -2147483647] = np.nan
    return a


def hist_median(h, scale=1.0):
    """Median of a histogram (bin index x scale), NaN if empty."""
    tot = h.sum()
    if tot == 0:
        return float("nan")
    return float(np.searchsorted(np.cumsum(h), tot / 2.0) * scale)


def read_table(path):
    if not path:
        return []
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt") as fh:
        lines = [l for l in fh if l.strip()]
    if not lines:
        return []
    return list(csv.DictReader(lines, delimiter="\t"))


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else float("nan")
    except (TypeError, ValueError):
        return float("nan")


class Metrics:
    """Streams the read metrics table (read_filter VCF order) alongside the VCF."""

    def __init__(self, path):
        self.fh = gzip.open(path, "rt")
        self.cols = self.fh.readline().rstrip("\n").split("\t")

    def next(self):
        line = self.fh.readline()
        if not line:
            return None
        return dict(zip(self.cols, line.rstrip("\n").split("\t")))


def scan(args, P):
    vcf = VCF(args.vcf)
    samples = list(vcf.samples)
    n = len(samples)
    male = args.sex == "M"
    S = {k: np.zeros(n) for k in ("n_private", "n_shared", "n_called", "n_sites")}
    dp_hist = np.zeros((n, DP_MAX + 1))
    vaf_sum = {k: np.zeros(n) for k in ("private", "shared")}
    vaf_n = {k: np.zeros(n) for k in ("private", "shared")}
    tree_cols = []
    rf = None
    if args.read_metrics:
        rf = {"tested": np.zeros(n), "removed": np.zeros(n), "one_strand": np.zeros(n), "flags": {}}
        mut_reads = [[] for _ in range(n)]
        M = Metrics(args.read_metrics)
    n_rec = 0
    for v in vcf:
        is_pass = v.FILTER is None
        if rf is None and not is_pass:
            continue
        n_rec += 1
        row = None
        if rf is not None:
            # one metrics row per read_filter record (biallelic), in VCF order
            row = M.next()
            if row is None or (row["chrom"], int(row["pos"]), row["ref"], row["alt"]) != (v.CHROM, v.POS, v.REF, v.ALT[0]):
                sys.exit(f"read metrics row does not match VCF record {v.CHROM}:{v.POS} {v.REF}>{v.ALT[0]}")
        ad = fmt_int(v, "AD", n)
        dp = fmt_int(v, "DP", n)[:, 0]
        gt = v.gt_types.copy()
        auto = v.CHROM in AUTOSOMES
        scale = 2.0 if hemizygous(v.CHROM, v.POS, male) else 1.0
        for j, alt in enumerate(v.ALT):
            if len(alt) != 1 or len(v.REF) != 1 or alt == "*":
                continue
            nv = ad[:, j + 1] if ad.shape[1] > j + 1 else np.full(n, np.nan)
            ref_ad = ad[:, 0]
            nr = np.where(np.isnan(dp), ref_ad + np.nan_to_num(nv), dp)
            nr = np.fmax(nr, nv)
            called = (gt != 2) & ~np.isnan(nr) & (nr > 0)
            with np.errstate(invalid="ignore", divide="ignore"):
                vaf = np.where(called, nv / nr, np.nan)
                car = called & (nv >= P["carrier_min_alt"]) & (vaf >= P["vaf_present"] * scale)
            k = int(car.sum())
            if row is not None and j == 0:
                if k == 1:
                    i = int(np.flatnonzero(car)[0])
                    rf["tested"][i] += 1
                    flt = row.get("filter", "PASS")
                    if flt != "PASS":
                        rf["removed"][i] += 1
                        for f in flt.split(";"):
                            rf["flags"].setdefault(f, np.zeros(n))[i] += 1
                    fwd, rev = num(row.get("fwd")), num(row.get("rev"))
                    if fwd + rev > 0 and min(fwd, rev) == 0:
                        rf["one_strand"][i] += 1
                    m = num(row.get("n_mut_reads"))
                    if not math.isnan(m):
                        mut_reads[i].append(m)
            if not is_pass:
                continue
            S["n_sites"] += 1
            S["n_called"] += called
            if j == 0:
                d = np.clip(np.nan_to_num(nr), 0, DP_MAX).astype(int)
                np.add.at(dp_hist, (np.flatnonzero(called), d[called]), 1)
            if k == 0:
                continue
            kind = "private" if k == 1 else "shared"
            S["n_" + kind] += car
            if auto:
                vaf_sum[kind][car] += vaf[car]
                vaf_n[kind][car] += 1
            if k >= P["tree_min_carriers"]:
                tree_cols.append(np.where(called, car.astype(np.int8), np.int8(-1)))
    if rf is not None and M.next() is not None:
        sys.exit("the read metrics table has more rows than the VCF has records")
    out = {s: {"in_vcf": "TRUE"} for s in samples}
    for i, s in enumerate(samples):
        o = out[s]
        o["n_private"] = int(S["n_private"][i])
        o["n_shared"] = int(S["n_shared"][i])
        tot = S["n_private"][i] + S["n_shared"][i]
        o["private_frac"] = S["n_private"][i] / tot if tot else float("nan")
        o["missing_frac"] = 1 - S["n_called"][i] / S["n_sites"][i] if S["n_sites"][i] else float("nan")
        o["median_depth"] = hist_median(dp_hist[i])
        for kind in ("private", "shared"):
            o[f"{kind}_vaf_mean"] = vaf_sum[kind][i] / vaf_n[kind][i] if vaf_n[kind][i] else float("nan")
        if rf is not None:
            t = rf["tested"][i]
            o["rf_private_tested"] = int(t)
            o["rf_private_removed_frac"] = rf["removed"][i] / t if t else float("nan")
            o["rf_private_one_strand_frac"] = rf["one_strand"][i] / t if t else float("nan")
            o["rf_private_mut_reads_median"] = float(np.median(mut_reads[i])) if mut_reads[i] else float("nan")
            for f, a in sorted(rf["flags"].items()):
                o[f"rf_{f}_frac"] = a[i] / t if t else float("nan")
    G = np.column_stack(tree_cols).T if tree_cols else np.zeros((0, n), np.int8)
    print(f"{n_rec:,} records, {n} clones, {G.shape[0]:,} sites with >= {P['tree_min_carriers']} carriers for the tree",
          file=sys.stderr)
    return samples, out, G


def join_tables(out, args):
    for r in read_table(args.coverage):
        o = out.setdefault(r["sample"], {"in_vcf": "FALSE"})
        o["coverage_pass"] = r.get("pass", "NA")
        o["cov_mean_depth"] = num(r.get("mean_depth"))
        o["cov_median_depth"] = num(r.get("median_depth"))
        o["cov_frac_10x"] = num(r.get("frac_10x"))
    for r in read_table(args.sensitivity):
        o = out.setdefault(r["sample"], {"in_vcf": "FALSE"})
        o["sensitivity"] = num(r.get("sensitivity"))
        o["sensitivity_incl_masked"] = num(r.get("sensitivity_incl_masked"))
    for r in read_table(args.ascat):
        o = out.setdefault(r["sample"], {"in_vcf": "FALSE"})
        o["ascat_fit_ok"] = r.get("fit_ok", "NA")
        for c in ("purity", "ploidy", "goodness_of_fit", "altered_mb", "tumour_mapd"):
            if c in r:
                o["ascat_" + c] = num(r[c])
    for r in read_table(args.clonality):
        o = out.setdefault(r["sample"], {"in_vcf": "FALSE"})
        o["clonality_status"] = r.get("status", "NA")
        o["clon_n_components"] = num(r.get("n_components"))
        if r.get("major") == "TRUE" or "clon_major_vaf" not in o:
            o["clon_major_vaf"] = num(r.get("vaf"))
            o["clon_major_prop"] = num(r.get("prop"))


def robust_z(x, floor):
    x = np.asarray(x, float)
    ok = np.isfinite(x)
    z = np.full(x.shape, np.nan)
    if ok.sum() < 4:
        return z, float("nan"), float("nan")
    med = np.median(x[ok])
    s = max(1.4826 * np.median(np.abs(x[ok] - med)), floor)
    z[ok] = 0.0 if s == 0 else (x[ok] - med) / s
    return z, med, s


def score(samples, out, cutoff):
    vs = samples
    dep = np.array([out[s].get("median_depth", np.nan) for s in vs], float)
    lp = np.log10(np.array([out[s]["n_private"] for s in vs], float) + 1)
    ok = np.isfinite(dep) & (dep > 0)
    if ok.sum() >= 4:
        b, a = np.polyfit(np.log10(dep[ok]), lp[ok], 1)
        for i, s in enumerate(vs):
            out[s]["private_burden_vs_depth"] = lp[i] - (a + b * np.log10(dep[i])) if ok[i] else float("nan")
    centre = {}
    for col, _, log, floor in SCORED:
        x = np.array([out[s].get(col, np.nan) for s in vs], float)
        if not np.isfinite(x).any():
            continue
        xt = np.log10(x + 1) if log else x
        z, med, sc = robust_z(xt, floor)
        centre[col] = (med, sc, log)
        for i, s in enumerate(vs):
            out[s]["z_" + col] = z[i]
    for s in vs:
        hits = []
        for c, *_ in SCORED:
            z = out[s].get("z_" + c, float("nan"))
            if math.isfinite(z) and abs(z) >= cutoff:
                hits.append(f"{c}:{'high' if z > 0 else 'low'}")
        out[s]["n_outlier_metrics"] = len(hits)
        out[s]["outlier_metrics"] = ",".join(hits) or "."
    return centre


def write_table(path, out, order):
    lead = ["sample", "in_vcf", "n_outlier_metrics", "outlier_metrics", "coverage_pass", "ascat_fit_ok",
            "clonality_status"]
    cols = []
    for o in out.values():
        cols += [c for c in o if c not in cols and c not in lead]
    zc = [c for c in cols if c.startswith("z_")]
    cols = lead + [c for c in cols if not c.startswith("z_")] + zc

    def f(v):
        if v is None:
            return "NA"
        if isinstance(v, float):
            return "NA" if not math.isfinite(v) else f"{v:.4g}"
        return str(v)

    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for s in order:
            o = {"sample": s, **out[s]}
            fh.write("\t".join(f(o.get(c)) for c in cols) + "\n")


def distances(G):
    """Pairwise and root distances (SNVs): mismatched carrier calls over the sites both have, x the number of sites."""
    A = (G == 1).astype(np.float32)
    B = (G == 0).astype(np.float32)
    V = A + B
    mism = A.T @ B + B.T @ A
    comp = V.T @ V
    with np.errstate(invalid="ignore", divide="ignore"):
        D = np.where(comp > 0, mism / comp, np.nan) * G.shape[0]
        root = A.sum(0) / V.sum(0) * G.shape[0]
    fill = np.nanmax(D) if np.isfinite(D).any() else 0.0
    D = np.where(np.isfinite(D), D, fill)
    root = np.where(np.isfinite(root), root, fill)
    np.fill_diagonal(D, 0.0)
    return D, root


def nearest(samples, out, D):
    n = len(samples)
    if n < 2:
        return
    M = D + np.diag(np.full(n, np.inf))
    j = M.argmin(1)
    for i, s in enumerate(samples):
        out[s]["nearest_clone"] = samples[j[i]]
        out[s]["nearest_dist"] = float(M[i, j[i]])


def nj_tree(samples, D, root):
    n = len(samples)
    if n < 2:
        return None
    names = samples + [ROOT]
    full = np.zeros((n + 1, n + 1))
    full[:n, :n] = D
    full[:n, n] = full[n, :n] = root
    lower = [[float(full[i, j]) for j in range(i)] + [0.0] for i in range(n + 1)]
    tree = DistanceTreeConstructor().nj(DistanceMatrix(names, lower))
    tree.root_with_outgroup(ROOT)
    for c in tree.find_clades():
        if c.branch_length is not None and c.branch_length < 0:
            c.branch_length = 0.0
        if not c.is_terminal():
            c.name = None
    tree.ladderize()
    return tree


def plot(path, args, samples, out, centre, tree, n_sites):
    cutoff = args.P["z_cutoff"]
    flagged = {s for s in samples if out[s]["n_outlier_metrics"] > 0}
    with PdfPages(path) as pdf:
        # page 1: tree
        n = len(samples)
        fig, ax = plt.subplots(figsize=(11, max(4, 0.22 * (n + 1) + 1.5)))
        if tree is None:
            ax.text(0.5, 0.5, "No tree: fewer than 2 clones or no shared SNVs", ha="center", va="center")
            ax.axis("off")
        else:
            def lab(c):
                if not c.is_terminal():
                    return None
                if c.name == ROOT:
                    return f" {ROOT}"
                o = out[c.name]
                hits = o["outlier_metrics"].split(",")
                more = f" +{len(hits) - 2}" if len(hits) > 2 else ""
                tag = f"  [{', '.join(hits[:2])}{more}]" if c.name in flagged else ""
                sens = o.get("sensitivity", float("nan"))
                sens = f", sensitivity {sens:.2f}" if math.isfinite(sens) else ""
                return f" {c.name}  ({o['n_private']:,} private{sens}){tag}"

            Phylo.draw(tree, axes=ax, do_show=False, label_func=lab,
                       label_colors=lambda l: OUTLIER if l.strip().split(" ")[0] in flagged else INK)
            # room for the tip labels to the right of the deepest tip
            depth = max(tree.depths().values())
            ax.set_xlim(-0.02 * depth, depth * 1.9)
            ax.set_xlabel("Branch length (SNVs)")
            ax.set_ylabel("")
            ax.set_yticks([])
            for sp in ("top", "right", "left"):
                ax.spines[sp].set_visible(False)
        ax.set_title(f"{args.donor} · {args.stage}: neighbour-joining tree\n"
                     f"Hamming distance over {n_sites:,} SNVs with >= {args.P['tree_min_carriers']} carriers; "
                     f"orange: clones with |z| >= {cutoff:g} on any metric", fontsize=9, loc="left")
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)

        # page 2: one strip per scored metric, plus private SNVs vs depth and vs sensitivity
        panels = [(c, t, lg) for c, t, lg, _ in SCORED if c in centre]
        scatters = [("median_depth", "Median depth at SNVs")]
        sens = np.array([out[s].get("sensitivity", np.nan) for s in samples], float)
        if np.isfinite(sens).any():
            scatters.append(("sensitivity", "Sensitivity"))
        k = len(panels) + len(scatters)
        ncol = 3
        nrow = math.ceil(k / ncol)
        fig, axes = plt.subplots(nrow, ncol, figsize=(11, 2.1 * nrow + 0.8), squeeze=False)
        axes = axes.ravel()
        rng = np.random.default_rng(1)
        jit = rng.uniform(-0.3, 0.3, len(samples))
        for a, (col, title, lg) in zip(axes, panels):
            x = np.array([out[s].get(col, np.nan) for s in samples], float)
            zz = np.array([out[s].get("z_" + col, np.nan) for s in samples], float)
            fl = np.isfinite(zz) & (np.abs(zz) >= cutoff)
            a.scatter(x[~fl], jit[~fl], s=14, color=POINT, alpha=0.8, linewidths=0)
            a.scatter(x[fl], jit[fl], s=22, color=OUTLIER, linewidths=0)
            for i in np.flatnonzero(fl & np.isfinite(x)):
                a.annotate(samples[i], (x[i], jit[i]), fontsize=6, color=OUTLIER, xytext=(3, 2),
                           textcoords="offset points")
            med, sc, _ = centre[col]
            for m in (-cutoff, cutoff):
                if np.isfinite(sc) and sc > 0:
                    v = med + m * sc
                    a.axvline(10 ** v - 1 if lg else v, color="#9ca3af", lw=0.8, ls="--")
            if lg:
                a.set_xscale("symlog", linthresh=1)
            a.set_title(title, fontsize=8, loc="left")
            a.set_yticks([])
            a.set_ylim(-0.6, 0.6)
            a.tick_params(labelsize=7)
            for sp in ("top", "right", "left"):
                a.spines[sp].set_visible(False)
        pv = np.array([out[s]["n_private"] for s in samples], float)
        fl = np.array([s in flagged for s in samples])
        for a, (col, label) in zip(axes[len(panels):], scatters):
            x = np.array([out[s].get(col, np.nan) for s in samples], float)
            a.scatter(x[~fl], pv[~fl] + 1, s=14, color=POINT, linewidths=0)
            a.scatter(x[fl], pv[fl] + 1, s=22, color=OUTLIER, linewidths=0)
            for i in np.flatnonzero(fl & np.isfinite(x)):
                a.annotate(samples[i], (x[i], pv[i] + 1), fontsize=6, color=OUTLIER, xytext=(3, 2),
                           textcoords="offset points")
            a.set_yscale("log")
            a.set_xlabel(label, fontsize=7)
            a.set_ylabel("Private SNVs + 1", fontsize=7)
            a.set_title(f"Private SNVs vs {label[0].lower() + label[1:]}", fontsize=8, loc="left")
            a.tick_params(labelsize=7)
            for sp in ("top", "right"):
                a.spines[sp].set_visible(False)
        for a in axes[k:]:
            a.axis("off")
        fig.suptitle(f"{args.donor} · {args.stage}: per-clone metrics; dashed lines: median ± {cutoff:g} robust SD; "
                     f"orange: |z| >= {cutoff:g}", fontsize=9, x=0.01, ha="left")
        fig.tight_layout()
        pdf.savefig(fig)
        plt.close(fig)


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("--vcf", required=True)
    a.add_argument("--donor", required=True)
    a.add_argument("--stage", required=True, help="label for titles (read_filter, phylo)")
    a.add_argument("--sex", required=True, choices=("M", "F"))
    a.add_argument("--params", required=True,
                   help="JSON: carrier_min_alt, vaf_present, z_cutoff, tree_min_carriers")
    a.add_argument("--read-metrics", help="read_filter read metrics (TSV, gzipped), in the VCF's record order")
    a.add_argument("--coverage", help="coverage table (library_coverage.tsv)")
    a.add_argument("--ascat", help="ASCAT per-clone summary")
    a.add_argument("--clonality", help="clonality table")
    a.add_argument("--sensitivity", help="snv_filter per-clone sensitivity table")
    a.add_argument("--out-tsv", required=True)
    a.add_argument("--out-nwk", required=True)
    a.add_argument("--out-pdf", required=True)
    args = a.parse_args()
    args.P = P = json.loads(args.params)

    samples, out, G = scan(args, P)
    D = root = None
    if len(samples) >= 2 and G.shape[0] > 0:
        D, root = distances(G)
        nearest(samples, out, D)
    join_tables(out, args)
    centre = score(samples, out, P["z_cutoff"])
    for s in out:
        out[s].setdefault("n_outlier_metrics", "NA")
        out[s].setdefault("outlier_metrics", "NA")
    order = sorted(samples, key=lambda s: (-out[s]["n_outlier_metrics"], s)) + sorted(set(out) - set(samples))
    write_table(args.out_tsv, out, order)

    tree = nj_tree(samples, D, root) if D is not None else None
    with open(args.out_nwk, "w") as fh:
        if tree is not None:
            Phylo.write(tree, fh, "newick")
    plot(args.out_pdf, args, samples, out, centre, tree, G.shape[0])
    fl = [s for s in samples if out[s]["n_outlier_metrics"] > 0]
    print(f"{len(fl)} of {len(samples)} clones with |z| >= {P['z_cutoff']:g} on any metric: "
          + (", ".join(f"{s} ({out[s]['outlier_metrics']})" for s in fl) or "none"), file=sys.stderr)


if __name__ == "__main__":
    main()
