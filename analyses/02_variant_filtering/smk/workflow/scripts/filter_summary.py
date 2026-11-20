#!/usr/bin/env python3
"""
Filtering outcomes across donors, grouped by the manifest's dataset.

Inputs, one file per donor and in the same donor order:
  --ledger         filter_stats/<donor>.filter_counts.tsv (SNV alleles removed / retained at each step)
  --fates          filter_stats/<donor>.sample_fates.tsv (each sample's fate)
  --snv-summary    snv_filter/<donor>.snv_filter_summary.tsv
  --read-summary   read_filter/<donor>.read_filter_summary.tsv
  --read-settings  read_filter/<donor>.read_filter_settings.json (min_mut_reads as applied, and its calibration)
  --sample-qc      filter_stats/sample_qc/<donor>.sample_qc.tsv

Outputs:
  filter_steps.tsv            per donor and step: SNV alleles entering, removed (all, and by reason) and retained,
                              as counts and as a share of the step's input; dataset totals as donor 'all'
  flag_summary.tsv            per donor, snv_filter and read_filter flag: alleles flagged and flagged by that flag
                              only, and their share of the alleles the filter tested; dataset totals as donor 'all'
  read_filter_thresholds.tsv  per donor: min_mut_reads as applied and its calibration
  clone_fates.tsv             per sample: removed (normal, excluded, coverage), or kept as a clone and then clonal or
                              not (the clonality filter); 'fate' is the first of these that applies
  clone_qc.tsv                per clone: sample_qc's table (without z-scores)
  pdf                         the same, one page each
"""

import argparse
import csv
import json
import math
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import FuncFormatter, LogLocator, NullFormatter

# categorical slots in fixed order, sequential ramp, text inks (light surface)
SLOTS = ["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948"]
SEQ = LinearSegmentedColormap.from_list("seq", ["#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"])
INK, INK2, GRID = "#1f1f1e", "#5f5e5a", "#d3d1c7"
FATES = ["clonal", "non_clonal", "too_few_sites", "coverage", "normal", "excluded", "no_clonality"]
FATE_LABEL = {"clonal": "kept (clonal)", "non_clonal": "not clonal", "too_few_sites": "too few sites",
              "coverage": "failed coverage", "normal": "normal", "excluded": "excluded library",
              "no_clonality": "kept, no clonality fit"}
QC = [("n_private", "Private SNVs", True), ("n_shared", "Shared SNVs", True), ("sensitivity", "Sensitivity", False),
      ("median_depth", "Median depth at PASS sites", False), ("ascat_purity", "ASCAT purity", False),
      ("clon_major_vaf", "Major clonal VAF", False)]


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def num(v):
    try:
        x = float(v)
    except (TypeError, ValueError):
        return math.nan
    return x


def share(n, d):
    return n / d if d else math.nan


def fmt(v):
    if v is None:
        return "NA"
    if isinstance(v, float):
        return "NA" if not math.isfinite(v) else f"{v:.6g}"
    return str(v)


def write(path, cols, rows):
    with open(path, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(r.get(c)) for c in cols) + "\n")


def step_table(donors, ledgers):
    """Per donor and step: input, removed by reason, retained. Dataset totals as donor 'all'."""
    rows, steps = [], {}
    for d, path in zip(donors, ledgers):
        al = [r for r in read_tsv(path) if r["level"] == "allele" and r["type"] == "snp"]
        kept = {}
        removed = defaultdict(dict)
        for r in al:
            o = int(r["step_order"])
            steps[o] = r["step"]
            if r["status"] == "retained":
                kept[o] = int(r["n"])
            else:
                removed[o][r["reason"]] = int(r["n"])
        prev = kept.get(0, 0)
        for o in sorted(o for o in kept if o > 0):
            n_rm = sum(removed[o].values())
            base = dict(dataset=d["dataset"], donor=d["donor"], step_order=o, step=steps[o], n_in=prev)
            rows.append({**base, "reason": "all_removed", "n": n_rm, "share_of_step_input": share(n_rm, prev)})
            for reason, n in removed[o].items():
                rows.append({**base, "reason": reason, "n": n, "share_of_step_input": share(n, prev)})
            rows.append({**base, "reason": "retained", "n": kept[o], "share_of_step_input": share(kept[o], prev)})
            prev = kept[o]
    tot = defaultdict(lambda: [0, 0])
    for r in rows:
        k = (r["dataset"], r["step_order"], r["step"], r["reason"])
        tot[k][0] += r["n"]
        tot[k][1] += r["n_in"]
    for (ds, o, step, reason), (n, n_in) in sorted(tot.items()):
        rows.append(dict(dataset=ds, donor="all", step_order=o, step=step, reason=reason, n_in=n_in, n=n,
                         share_of_step_input=share(n, n_in)))
    return rows


def flag_table(donors, snv_paths, read_paths):
    rows = []
    for d, sp, rp in zip(donors, snv_paths, read_paths):
        for stage, path in (("snv_filter", sp), ("read_filter", rp)):
            t = read_tsv(path)
            total = int(next(r["n_sites"] for r in t if r["filter"] == "total"))
            for r in t:
                if r["filter"] == "total":
                    continue
                n, only = int(r["n_sites"]), (int(r["n_only_filter"]) if r["n_only_filter"] else math.nan)
                rows.append(dict(dataset=d["dataset"], donor=d["donor"], stage=stage, flag=r["filter"], n_tested=total,
                                 n_flagged=n, n_only_flag=only, share_flagged=share(n, total),
                                 share_only_flag=share(only, total)))
    tot = defaultdict(lambda: [0, 0, 0])
    for r in rows:
        k = (r["dataset"], r["stage"], r["flag"])
        tot[k][0] += r["n_tested"]
        tot[k][1] += r["n_flagged"]
        tot[k][2] += 0 if math.isnan(r["n_only_flag"]) else r["n_only_flag"]
    for (ds, stage, flag), (t, n, only) in sorted(tot.items()):
        only = math.nan if flag == "PASS" else only
        rows.append(dict(dataset=ds, donor="all", stage=stage, flag=flag, n_tested=t, n_flagged=n, n_only_flag=only,
                         share_flagged=share(n, t), share_only_flag=share(only, t)))
    return rows


def threshold_table(donors, paths):
    rows = []
    for d, p in zip(donors, paths):
        with open(p) as fh:
            s = json.load(fh)
        rows.append({"dataset": d["dataset"], "donor": d["donor"],
                     **{k: v for k, v in s.items() if k.startswith("min_mut_reads")}})
    cols = ["dataset", "donor"] + sorted({k for r in rows for k in r} - {"dataset", "donor"},
                                         key=lambda k: (k != "min_mut_reads", k))
    return cols, rows


def fate_table(donors, paths):
    rows = []
    for d, p in zip(donors, paths):
        for r in read_tsv(p):
            if r["status"] == "removed":
                fate = r["reason"]
            elif r["clonality"] in ("NA", ""):
                fate = "no_clonality"
            else:
                fate = "clonal" if r["clonality"] == "clonal" else r["clonality"]
            rows.append(dict(dataset=d["dataset"], donor=d["donor"], sample=r["sample"], status=r["status"],
                             reason=r["reason"], clonality=r["clonality"], fate=fate))
    return rows


def qc_table(donors, paths):
    rows, cols = [], ["dataset", "donor"]
    for d, p in zip(donors, paths):
        for r in read_tsv(p):
            rows.append({"dataset": d["dataset"], "donor": d["donor"], **r})
            cols += [c for c in r if c not in cols and not c.startswith("z_")]
    return cols, rows


# ---- plots ----

def style(ax):
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color(GRID)
    ax.tick_params(colors=INK2, labelsize=7, length=2)


def row_order(donors):
    """Donors grouped by dataset (manifest order within), each group followed by its 'all' row."""
    out = []
    for ds in dict.fromkeys(d["dataset"] for d in donors):
        out += [(ds, d["donor"]) for d in donors if d["dataset"] == ds]
        if sum(d["dataset"] == ds for d in donors) > 1:
            out.append((ds, "all"))
    return out


def heatmap(ax, M, rows, cols, title, note=None):
    ax.imshow(np.ma.masked_invalid(M), cmap=SEQ, vmin=0, vmax=1, aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M[i, j]
            if math.isfinite(v):
                ax.text(j, i, f"{100 * v:.0f}" if v >= 0.005 or v == 0 else "<1", ha="center", va="center",
                        fontsize=6.5, color="white" if v > 0.5 else INK)
    ax.set_xticks(range(len(cols)), cols, rotation=40, ha="right")
    ax.set_yticks(range(len(rows)), [f"{ds} · all" if d == "all" else d for ds, d in rows])
    for lab, (_, d) in zip(ax.get_yticklabels(), rows):
        if d == "all":
            lab.set_fontweight("bold")
    for i in range(1, len(rows)):
        if rows[i][0] != rows[i - 1][0]:
            ax.axhline(i - 0.5, color="white", lw=3)
    ax.tick_params(labelsize=7, length=0, colors=INK2)
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.set_title(title, fontsize=9, loc="left", color=INK)
    if note:
        ax.text(0, -0.02, note, transform=ax.transAxes, fontsize=7, color=INK2, va="top")


def page_steps(pdf, steps, rows):
    order = sorted({(r["step_order"], r["step"]) for r in steps})
    idx = {(r["dataset"], r["donor"], r["step_order"]): r for r in steps if r["reason"] == "all_removed"}
    last = {(r["dataset"], r["donor"]): r["n"] for r in steps if r["reason"] == "retained"
            and r["step_order"] == order[-1][0]}
    M = np.array([[share(idx[(ds, d, o)]["n"], idx[(ds, d, o)]["n_in"]) if (ds, d, o) in idx else math.nan
                   for o, _ in order] for ds, d in rows])
    fig, ax = plt.subplots(figsize=(11, 1.6 + 0.32 * len(rows)))
    heatmap(ax, M, rows, [s for _, s in order],
            "SNV alleles removed at each step, % of the alleles entering it",
            None)
    for i, key in enumerate(rows):
        if key in last:
            ax.text(len(order) - 0.4, i, f"{last[key]:,} kept", va="center", fontsize=7, color=INK2)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def page_flags(pdf, flags, rows):
    fig, axes = plt.subplots(1, 2, figsize=(13, 1.8 + 0.32 * len(rows)), gridspec_kw={"width_ratios": [11, 7]})
    for ax, stage in zip(axes, ("snv_filter", "read_filter")):
        sub = [r for r in flags if r["stage"] == stage and r["flag"] != "PASS"]
        names = list(dict.fromkeys(r["flag"] for r in sub))
        idx = {(r["dataset"], r["donor"], r["flag"]): r["share_flagged"] for r in sub}
        M = np.array([[idx.get((ds, d, f), math.nan) for f in names] for ds, d in rows])
        heatmap(ax, M, rows, names, f"{stage}: alleles flagged, % of alleles tested (flags overlap)")
        if ax is axes[1]:
            ax.set_yticklabels([])
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def page_fates(pdf, fates, donors):
    names = [d["donor"] for d in donors]
    cnt = {d: defaultdict(int) for d in names}
    for r in fates:
        cnt[r["donor"]][r["fate"]] += 1
    present = [f for f in FATES if any(cnt[d][f] for d in names)]
    other = sorted({r["fate"] for r in fates} - set(FATES))
    present += other
    colors = {f: SLOTS[i % len(SLOTS)] for i, f in enumerate(FATES + other)}
    fig, ax = plt.subplots(figsize=(10, 1.6 + 0.32 * len(names)))
    y = np.arange(len(names))[::-1]
    left = np.zeros(len(names))
    for f in present:
        tot = np.array([sum(cnt[d].values()) for d in names], float)
        v = np.array([cnt[d][f] for d in names]) / np.where(tot > 0, tot, np.nan)
        ax.barh(y, v, left=left, color=colors[f], edgecolor="white", linewidth=1, height=0.7,
                label=FATE_LABEL.get(f, f))
        left += np.nan_to_num(v)
    for yi, d in zip(y, names):
        ax.text(1.01, yi, f"{cnt[d]['clonal']} of {sum(cnt[d].values())} kept", va="center", fontsize=7, color=INK2)
    ax.set_yticks(y, [f"{d}  ({next(x['dataset'] for x in donors if x['donor'] == d)})" for d in names])
    ax.set_xlim(0, 1)
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{100 * v:.0f}%"))
    ax.set_xlabel("Share of the donor's samples", fontsize=7, color=INK2)
    ax.set_title("Sample fates: removed before filtering, or kept and then clonal or not", fontsize=9, loc="left",
                 color=INK)
    ax.legend(ncol=len(present), fontsize=7, frameon=False, loc="upper left",
              bbox_to_anchor=(0, -0.08 - 0.6 / len(names)))
    style(ax)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def page_thresholds(pdf, thr, donors):
    names = [d["donor"] for d in donors]
    by = {r["donor"]: r for r in thr}
    y = np.arange(len(names))[::-1]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 1.6 + 0.32 * len(names)), sharey=True)
    k = np.array([num(by[d].get("min_mut_reads")) for d in names])
    sens = np.array([num(by[d].get("min_mut_reads_expected_sensitivity")) for d in names])
    a1.scatter(k, y, s=40, color=SLOTS[0], zorder=3)
    for yi, kv in zip(y, k):
        if math.isfinite(kv):
            a1.text(kv + 0.25, yi, f"{kv:.0f}", va="center", fontsize=7, color=INK)
    a1.set_xlim(0, np.nanmax(k) + 2 if np.isfinite(k).any() else 10)
    a1.set_xlabel("min_mut_reads (mutant reads required)", fontsize=7, color=INK2)
    a1.set_title("Read-filter threshold as applied", fontsize=9, loc="left", color=INK)
    a2.barh(y, np.nan_to_num(sens), color=SLOTS[0], height=0.6)
    for yi, s in zip(y, sens):
        a2.text((s if math.isfinite(s) else 0) + 0.01, yi, f"{s:.2f}" if math.isfinite(s) else "not calibrated",
                va="center", fontsize=7, color=INK2)
    a2.set_xlim(0, 1.15)
    a2.set_xlabel("Expected share of real private SNVs kept", fontsize=7, color=INK2)
    a2.set_title("Its expected sensitivity (auto threshold)", fontsize=9, loc="left", color=INK)
    a1.set_yticks(y, names)
    for a in (a1, a2):
        style(a)
        a.grid(axis="x", color=GRID, lw=0.5)
        a.set_axisbelow(True)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def page_qc(pdf, qc, donors):
    names, dsets = [d["donor"] for d in donors], [d["dataset"] for d in donors]
    clones = [r for r in qc if r.get("in_vcf") in ("True", "TRUE", "1", "true")]
    fig, axes = plt.subplots(2, 3, figsize=(13, 2.5 + 0.55 * len(names)))
    rng = np.random.default_rng(1)
    for a, (col, label, log) in zip(axes.ravel(), QC):
        y = np.arange(len(names))[::-1]
        for yi, d in zip(y, names):
            rs = [r for r in clones if r["donor"] == d]
            v = np.array([num(r.get(col)) for r in rs])
            flagged = np.array([num(r.get("n_outlier_metrics")) > 0 for r in rs], bool)
            ok = np.isfinite(v) & ((v > -1) if log else True)
            if log:
                v = v + 1
            j = yi + rng.uniform(-0.25, 0.25, len(v))
            a.scatter(v[ok & ~flagged], j[ok & ~flagged], s=8, color=SLOTS[0], alpha=0.7, lw=0)
            a.scatter(v[ok & flagged], j[ok & flagged], s=10, color=SLOTS[1], lw=0)
            if ok.any():
                a.plot([np.median(v[ok])] * 2, [yi - 0.35, yi + 0.35], color=INK, lw=1.2)
        if log:
            a.set_xscale("log")
            a.xaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
            a.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:,.0f}"))
            a.xaxis.set_minor_formatter(NullFormatter())
            label += " + 1"
        a.set_yticks(y, [f"{d}  ({ds})" for d, ds in zip(names, dsets)] if a in axes[:, 0] else [])
        a.set_title(label, fontsize=8, loc="left", color=INK)
        style(a)
        a.grid(axis="x", color=GRID, lw=0.5)
        a.set_axisbelow(True)
    fig.suptitle("Clones in the phylogenetic input; black tick: donor median; orange: flagged by sample_qc",
                 fontsize=9, x=0.01, ha="left", color=INK)
    fig.tight_layout()
    pdf.savefig(fig)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--donors", required=True, help='JSON list of {"donor", "dataset"}, in the order of the inputs')
    for a in ("ledger", "fates", "snv-summary", "read-summary", "read-settings", "sample-qc"):
        ap.add_argument(f"--{a}", required=True, nargs="+")
    for a in ("steps", "flags", "thresholds", "clone-fates", "clone-qc", "pdf"):
        ap.add_argument(f"--out-{a}", required=True)
    args = ap.parse_args()
    donors = json.loads(args.donors)
    n = len(donors)
    for a in ("ledger", "fates", "snv_summary", "read_summary", "read_settings", "sample_qc"):
        if len(getattr(args, a)) != n:
            ap.error(f"--{a.replace('_', '-')}: {len(getattr(args, a))} files for {n} donors")

    steps = step_table(donors, args.ledger)
    write(args.out_steps, ["dataset", "donor", "step_order", "step", "reason", "n_in", "n", "share_of_step_input"], steps)
    flags = flag_table(donors, args.snv_summary, args.read_summary)
    write(args.out_flags, ["dataset", "donor", "stage", "flag", "n_tested", "n_flagged", "n_only_flag", "share_flagged",
                           "share_only_flag"], flags)
    tcols, thr = threshold_table(donors, args.read_settings)
    write(args.out_thresholds, tcols, thr)
    fates = fate_table(donors, args.fates)
    write(args.out_clone_fates, ["dataset", "donor", "sample", "status", "reason", "clonality", "fate"], fates)
    qcols, qc = qc_table(donors, args.sample_qc)
    write(args.out_clone_qc, qcols, qc)

    rows = row_order(donors)
    with PdfPages(args.out_pdf) as pdf:
        page_steps(pdf, steps, rows)
        page_flags(pdf, flags, rows)
        page_fates(pdf, fates, donors)
        page_thresholds(pdf, thr, donors)
        page_qc(pdf, qc, donors)


if __name__ == "__main__":
    main()
