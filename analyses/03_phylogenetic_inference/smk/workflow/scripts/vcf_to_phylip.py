#!/usr/bin/env python3
"""
Convert the phylogenetic input VCF to a binary character alignment for MPBoot, with Sequoia's genotype calls.

Reads `bcftools query -H -f '%CHROM\\t%POS\\t%ALT[\\t%AD:%DP]\\n'` output on stdin and writes relaxed PHYLIP.
Each ALT allele is one character. Per clone, VAF = NV / NR, with NV the ALT read count (AD) and NR the depth
(DP, or the AD sum when DP is missing; never below NV):

    VAF <  vaf_absent              -> A  (absent; also a clone with 0 reads, as in Sequoia)
    VAF >= vaf_present             -> T  (present)
    in between                     -> ?  (ambiguous)
    no read counts (AD missing)    -> ?  (no call, or genotype masked inside a CNA in component 02)

In males, chrX and chrY outside the pseudoautosomal regions are hemizygous and both thresholds are doubled (Sequoia;
the same PARs as component 02's snv_filter). The last rule is not in Sequoia, which has no masked genotypes.

--sex auto infers sex as Sequoia does: female when the mean depth over the chrX/chrY sites is above 0.8 x the mean
depth over the autosomal sites, otherwise male. With no chrX/chrY sites, sex does not change any call.

States are written as DNA bases (A, T, ?) as Sequoia does, rather than MPBoot's BIN type, which aborts on missing data.
"""

import argparse
import re
import sys

ABSENT, PRESENT, AMBIGUOUS = "A", "T", "?"

# GRCh38 pseudoautosomal regions (1-based, inclusive), as in component 02 snv_filter.py
PAR = {"X": [(10001, 2781479), (155701383, 156030895)], "Y": [(10001, 2781479), (56887903, 57217415)]}
AUTOSOMES = {str(i) for i in range(1, 23)}
FEMALE_XY_DEPTH = 0.8                      # Sequoia: female when XY depth > 0.8 x autosomal depth

# Characters that break Newick or relaxed PHYLIP names
BAD_NAME = re.compile(r"[\s(),:;\[\]']")


def bare(chrom):
    return chrom[3:] if chrom.lower().startswith("chr") else chrom


def hemizygous(chrom, pos, male):
    chrom = bare(chrom)
    if not male or chrom not in PAR:
        return False
    return not any(s <= pos <= e for s, e in PAR[chrom])


def infer_sex(records):
    """Sequoia's rule on the mean depth (DP) of the sites; returns (sex, xy_depth, autosomal_depth)."""
    depth = {"xy": [], "auto": []}
    for chrom, _, _, fields in records:
        c = bare(chrom)
        group = "xy" if c in PAR else "auto" if c in AUTOSOMES else None
        if group:
            depth[group] += [d for d in (to_int(f.partition(":")[2]) for f in fields) if d is not None]
    xy = sum(depth["xy"]) / len(depth["xy"]) if depth["xy"] else None
    auto = sum(depth["auto"]) / len(depth["auto"]) if depth["auto"] else None
    if xy is None or not auto:
        return "F", xy, auto                  # no chrX/chrY sites (or no autosomal depth): sex changes no call
    return ("F" if xy > FEMALE_XY_DEPTH * auto else "M"), xy, auto


def to_int(x):
    return None if x in (".", "") else int(x)


def call(field, alt_index, absent, present):
    """Character for one clone and one ALT allele (1-based alt_index) from its 'AD:DP' field."""
    ad, _, dp = field.partition(":")
    ad = [to_int(a) for a in ad.split(",")]
    if not ad or ad[0] is None or alt_index >= len(ad) or ad[alt_index] is None:
        return AMBIGUOUS
    nv = ad[alt_index]
    nr = to_int(dp)
    if nr is None:
        nr = sum(a for a in ad if a is not None)
    nr = max(nr, nv)
    vaf = nv / nr if nr > 0 else 0.0           # no reads: VAF 0, absent (Sequoia sets depth 0 to 1)
    if vaf < absent:
        return ABSENT
    if vaf >= present:
        return PRESENT
    return AMBIGUOUS


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--sex", required=True, choices=["M", "F", "auto"])
    ap.add_argument("--vaf-absent", type=float, required=True)
    ap.add_argument("--vaf-present", type=float, required=True)
    ap.add_argument("--out", required=True, help="output PHYLIP")
    ap.add_argument("--stats", required=True, help="output TSV of per-sample character counts")
    args = ap.parse_args()
    if not 0 <= args.vaf_absent <= args.vaf_present <= 1:
        sys.exit("need 0 <= vaf_absent <= vaf_present <= 1")

    header = sys.stdin.readline().rstrip("\n").lstrip("# ").split("\t")
    # bcftools -H names sample columns like "[4]sample:AD"
    samples = [re.sub(r"^\[\d+\]", "", h).rsplit(":AD", 1)[0] for h in header[3:] if h]
    if not samples:
        sys.exit("no samples in input")
    if bad := [s for s in samples if BAD_NAME.search(s)]:
        sys.exit(f"sample names not allowed in Newick/PHYLIP: {', '.join(bad)}")
    if len(set(samples)) != len(samples):
        sys.exit("duplicate sample names")

    records = []
    for line in sys.stdin:
        f = line.rstrip("\n").split("\t")
        chrom, pos, alts, fields = f[0], int(f[1]), f[2].split(","), f[3:]
        if len(fields) != len(samples):
            sys.exit(f"{chrom}:{pos}: {len(fields)} samples, expected {len(samples)}")
        records.append((chrom, pos, alts, fields))

    sex = args.sex
    if sex == "auto":
        sex, xy, auto = infer_sex(records)
        fmt = lambda x: "none" if x is None else f"{x:.1f}"
        print(f"sex inferred: {sex} (mean depth chrX/chrY {fmt(xy)}, autosomes {fmt(auto)})", file=sys.stderr)
    male = sex == "M"

    cols = [[] for _ in samples]
    n_records = n_hemi = 0
    for chrom, pos, alts, fields in records:
        scale = 2.0 if hemizygous(chrom, pos, male) else 1.0
        n_hemi += scale == 2.0
        for k in range(1, len(alts) + 1):
            for col, field in zip(cols, fields):
                col.append(call(field, k, args.vaf_absent * scale, args.vaf_present * scale))
        n_records += 1
    n_chars = len(cols[0])
    if n_chars == 0:
        sys.exit("no sites in input")

    width = max(len(s) for s in samples)
    with open(args.out, "w") as fh:
        fh.write(f"{len(samples)} {n_chars}\n")
        for s, col in zip(samples, cols):
            fh.write(f"{s.ljust(width)}  {''.join(col)}\n")

    # Parsimony-informative: at least two samples in each state
    informative = sum(
        1 for j in range(n_chars)
        if sum(c[j] == PRESENT for c in cols) >= 2 and sum(c[j] == ABSENT for c in cols) >= 2
    )
    with open(args.stats, "w") as fh:
        fh.write("sample\tpresent\tabsent\tambiguous\n")
        for s, col in zip(samples, cols):
            fh.write(f"{s}\t{col.count(PRESENT)}\t{col.count(ABSENT)}\t{col.count(AMBIGUOUS)}\n")
    print(f"{len(samples)} samples, {n_records} records, {n_chars} characters ({n_hemi} records hemizygous), "
          f"{informative} parsimony-informative; sex {sex}, VAF absent < {args.vaf_absent}, "
          f"present >= {args.vaf_present}", file=sys.stderr)


if __name__ == "__main__":
    main()
