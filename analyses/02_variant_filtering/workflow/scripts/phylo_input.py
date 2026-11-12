#!/usr/bin/env python3
"""
One record per PASS SNV site, for CellPhy and stochastic character mapping (SCM)

The site-wise filter runs on biallelic SNVs split from multiallelic records, and a split record keeps only the
likelihoods of its own three genotypes: a clone that is C/G at an A>C,G site looks heterozygous in both records.
This rebuilds each PASS site from its original multiallelic record in the CNA-masked VCF to preserve PL scores:
  alleles  REF + the PASS SNV ALTs at the site, as single bases at the SNV's position (ALTs that failed a filter,
           deletions and '*' are dropped)
  PL       the original record's PL subset to genotypes among those alleles, rescaled so the best is 0
  GT, GQ   the best genotype, and the PL gap to the second best (capped at 99)
  AD, DP   AD subset to the kept alleles; DP as in the original record
CNA-masked clones (./.) stay missing. Biallelic sites come out with the same PL and GT as the input.

The original record of each SNV is read from INFO/OLD_MULTI (written by bcftools norm -m -any --old-rec-tag in
pgermlinepoly_input), or INFO/OLD_ATOM for records that were atomized but not split, or else the record itself.
"""

import argparse
import logging
import math
import sys
from collections import defaultdict

from cyvcf2 import VCF

MISSING = -2147483648                   # cyvcf2's missing integer


def pl_index(j, k):
    # VCF genotype order: index of genotype j/k (j <= k)
    j, k = min(j, k), max(j, k)
    return k * (k + 1) // 2 + j


def original(v):
    # (chrom, pos, ref, alts, allele index) of the record this SNV was split or atomized from
    tag = v.INFO.get("OLD_MULTI") or v.INFO.get("OLD_ATOM")
    if tag is None:
        return v.CHROM, v.POS, v.REF, tuple(v.ALT), 1
    chrom, pos, ref, alts, idx = tag.split("|")
    return chrom, int(pos), ref, tuple(alts.split(",")), int(idx)


def collect(pass_vcf):
    # PASS SNVs grouped by (original record, SNV position) -> kept allele indices of the original record
    sites = defaultdict(set)
    n = 0
    for v in VCF(pass_vcf):
        if v.FILTER is not None:         # cyvcf2: None means PASS
            continue
        chrom, pos, ref, alts, idx = original(v)
        off = v.POS - pos
        if ref[off] != v.REF or alts[idx - 1][off] != v.ALT[0]:
            sys.exit(f"{v.CHROM}:{v.POS} {v.REF}>{v.ALT[0]} does not match its original record {pos} {ref}>{alts}")
        sites[(chrom, pos, ref, alts, off)].add(idx)
        n += 1
    logging.info("%d PASS SNVs at %d sites", n, len(sites))
    return sites


def site_line(rec, off, kept, samples):
    # VCF text for one site; kept = original allele indices of the PASS ALTs
    bases = [rec.REF[off]]
    to_out = {0: 0}                                         # original allele -> output allele
    for i in sorted(kept):
        b = rec.ALT[i - 1][off]
        if b not in bases:
            bases.append(b)
        to_out[i] = bases.index(b)                         # two ALT haplotypes with the same base share an allele
    alleles = sorted(to_out)
    n_out = len(bases)
    pl = rec.format("PL")
    ad = rec.format("AD")
    dp = rec.format("DP")
    cols, het_alt = [], 0
    for s in range(len(samples)):
        if pl is None or pl[s][0] == MISSING:
            cols.append("./.")
            continue
        # likelihoods of output genotypes, summed over the original genotypes that map to each
        lik = [0.0] * (n_out * (n_out + 1) // 2)
        for a, j in enumerate(alleles):
            for k in alleles[a:]:
                v = pl[s][pl_index(j, k)]
                if v != MISSING:
                    lik[pl_index(to_out[j], to_out[k])] += 10 ** (-v / 10)
        if max(lik) == 0:
            cols.append("./.")
            continue
        top = max(lik)
        out_pl = [min(int(round(-10 * math.log10(x / top))), 2**31 - 2) if x > 0 else 2**31 - 2 for x in lik]
        best = out_pl.index(0)
        g = next((j, k) for k in range(n_out) for j in range(k + 1) if pl_index(j, k) == best)
        gq = min(sorted(out_pl)[1], 99)
        het_alt += g[0] > 0 and g[0] != g[1]
        out_ad = "."
        if ad is not None and ad[s][0] >= 0:
            sums = [0] * n_out
            for i in alleles:
                sums[to_out[i]] += max(int(ad[s][i]), 0)
            out_ad = ",".join(map(str, sums))
        out_dp = str(int(dp[s][0])) if dp is not None and dp[s][0] >= 0 else "."
        cols.append(f"{g[0]}/{g[1]}:{out_ad}:{out_dp}:{gq}:{','.join(map(str, out_pl))}")
    line = [rec.CHROM, str(rec.POS + off), ".", bases[0], ",".join(bases[1:]), ".", "PASS", ".", "GT:AD:DP:GQ:PL"]
    return "\t".join(line + cols), n_out, het_alt


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pass-vcf", required=True, help="snv_filter output (soft-masked, biallelic SNVs)")
    p.add_argument("--orig-vcf", required=True, help="CNA-masked multiallelic VCF (cna_mask_vcf output), indexed")
    args = p.parse_args()
    logging.basicConfig(level=logging.INFO, stream=sys.stderr, format="%(asctime)s phylo_input: %(message)s",
                        datefmt="%Y-%m-%d %H:%M:%S")

    sites = collect(args.pass_vcf)
    by_pos = defaultdict(list)                              # (chrom, SNV pos) -> sites
    for key in sites:
        by_pos[(key[0], key[1] + key[4])].append(key)

    orig = VCF(args.orig_vcf)
    if "PL" not in {h.info().get("ID") for h in orig.header_iter() if h.type == "FORMAT"}:
        sys.exit(f"{args.orig_vcf} has no FORMAT/PL; CellPhy and SCM need genotype likelihoods")
    samples = orig.samples
    hdr = [l for l in orig.raw_header.rstrip("\n").split("\n")]
    hdr.insert(-1, '##phylo_input=<Description="PASS SNV sites with REF + PASS ALTs, PL subset from the original '
                   'multiallelic record (scripts/phylo_input.py)">')
    print("\n".join(hdr))

    counts = defaultdict(int)
    for (chrom, snv_pos), keys in by_pos.items():
        if len(keys) > 1:                                   # two original records meet at one base after atomizing
            counts["skipped"] += 1
            logging.warning("%s:%d has PASS SNVs from %d original records; skipped", chrom, snv_pos, len(keys))
            continue
        _, pos, ref, alts, off = key = keys[0]
        rec = next((r for r in orig(f"{chrom}:{pos}-{pos}")
                    if r.POS == pos and r.REF == ref and tuple(r.ALT) == alts), None)
        if rec is None:
            sys.exit(f"original record {chrom}:{pos} {ref}>{','.join(alts)} not found in {args.orig_vcf}")
        line, n_alleles, het_alt = site_line(rec, off, sites[key], samples)
        print(line)
        counts[f"{n_alleles}_alleles"] += 1
        counts["het_alt_genotypes"] += het_alt
    for k in sorted(counts):
        logging.info("%s: %d", k, counts[k])


if __name__ == "__main__":
    main()
