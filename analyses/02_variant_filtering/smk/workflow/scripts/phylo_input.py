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

Site-wise override (--rescue): each listed SNV allele (chrom, pos, ref, alt) that did not pass the filters is added
from the joint input VCF (--joint-vcf), regardless of filter outcome. The listed SNV is matched to an ALT of a record
covering its position that differs from REF at that base only (as the filters count SNVs). --rescue-out lists each 
listed allele's source, and for those added, the record allele it came from 
(record_pos, record_ref, record_alt: split, not atomized):
  filters           passed the filters (nothing added)
  input_vcf         added from the joint input VCF
  not_in_input_vcf  no record of the joint input VCF has it
  skipped           its position has PASS SNVs from two original records (as for every such site)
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


def snv_alt(rec, pos, ref, alt):
    # index of rec's ALT that is the SNV ref>alt at pos (differs from REF at that base only), or None
    off = pos - rec.POS
    if not 0 <= off < len(rec.REF) or rec.REF[off].upper() != ref:
        return None
    for i, a in enumerate(rec.ALT, 1):
        if (len(a) == len(rec.REF) and a[off].upper() == alt
                and sum(x != y for x, y in zip(a.upper(), rec.REF.upper())) == 1):
            return i
    return None


def read_rescue(path):
    # listed alleles: (chrom, pos) -> [(ref, alt)], in file order
    out = defaultdict(list)
    if path:
        with open(path) as fh:
            h = fh.readline().rstrip("\n").split("\t")
            c = [h.index(k) for k in ("chrom", "pos", "ref", "alt")]
            for line in fh:
                r = line.rstrip("\n").split("\t")
                if r[0]:
                    out[(r[c[0]], int(r[c[1]]))].append((r[c[2]], r[c[3]]))
    return out


def site_line(rec, off, kept, cols, rescued=None):
    # VCF text for one site; kept = original allele indices of the ALTs to keep, cols = rec's sample index for each
    # output sample, rescued = the kept indices added by the override (None: no INFO/RESCUED)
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
    out, het_alt = [], 0
    for s in cols:
        if pl is None or pl[s][0] == MISSING:
            out.append("./.")
            continue
        # likelihoods of output genotypes, summed over the original genotypes that map to each
        lik = [0.0] * (n_out * (n_out + 1) // 2)
        for a, j in enumerate(alleles):
            for k in alleles[a:]:
                v = pl[s][pl_index(j, k)]
                if v != MISSING:
                    lik[pl_index(to_out[j], to_out[k])] += 10 ** (-v / 10)
        if max(lik) == 0:
            out.append("./.")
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
        out.append(f"{g[0]}/{g[1]}:{out_ad}:{out_dp}:{gq}:{','.join(map(str, out_pl))}")
    info = "."
    if rescued is not None:     # an output ALT is added by the override when every ALT merged into it is
        info = "RESCUED=" + ",".join(str(int(all(i in rescued for i in kept if to_out[i] == a))) for a in range(1, n_out))
    line = [rec.CHROM, str(rec.POS + off), ".", bases[0], ",".join(bases[1:]), ".", "PASS", info, "GT:AD:DP:GQ:PL"]
    return "\t".join(line + out), n_out, het_alt


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pass-vcf", required=True, help="snv_filter output (soft-masked, biallelic SNVs)")
    p.add_argument("--orig-vcf", required=True, help="CNA-masked multiallelic VCF (cna_mask_vcf output), indexed")
    p.add_argument("--joint-vcf", help="joint input VCF of the filtering pipeline, indexed (needed with --rescue)")
    p.add_argument("--rescue", help="override alleles to add whatever the filters said: TSV with columns chrom, pos, "
                   "ref, alt (optional)")
    p.add_argument("--rescue-out", help="TSV of each override allele's source (with --rescue)")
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
    hdr.insert(-1, '##INFO=<ID=RESCUED,Number=A,Type=Integer,Description="1: ALT added by the site-wise override '
                   '(config rescue_sites) from the joint input VCF, whatever the filters said (no CNA mask at this '
                   'site); 0: ALT that passed the filters">')
    print("\n".join(hdr))

    # override: listed alleles that did not pass, from the joint input VCF -> {(chrom, SNV pos): (record, off, kept,
    # added)}, and each listed allele's source
    rescue = read_rescue(args.rescue)
    from_joint, source, record = {}, {}, {}
    if rescue:
        if not args.joint_vcf:
            sys.exit("--rescue needs --joint-vcf")
        joint = VCF(args.joint_vcf)
        if missing := [s for s in samples if s not in joint.samples]:
            sys.exit(f"{args.joint_vcf} has no sample {', '.join(missing)}")
    for (chrom, snv_pos), alleles in rescue.items():
        keys = by_pos.get((chrom, snv_pos), [])
        if len(keys) > 1:
            source.update({(chrom, snv_pos, r, a): "skipped" for r, a in alleles})
            continue
        passed = set()                                      # (ref, alt) bases that passed at this position
        if keys:
            _, pos0, ref0, alts0, off0 = keys[0]
            passed = {(ref0[off0], alts0[i - 1][off0]) for i in sites[keys[0]]}
        todo = [x for x in alleles if x not in passed]
        source.update({(chrom, snv_pos, r, a): "filters" for r, a in alleles if (r, a) in passed})
        if not todo:
            continue
        recs = list(joint(f"{chrom}:{snv_pos}-{snv_pos}"))
        if keys:                                            # prefer the record the PASS ALTs came from
            recs.sort(key=lambda r: (r.POS, r.REF) != (pos0, ref0))
        rec = next((r for r in recs if any(snv_alt(r, snv_pos, *x) for x in todo)), None)
        if rec is None:
            source.update({(chrom, snv_pos, r, a): "not_in_input_vcf" for r, a in todo})
            continue
        added = {i for x in todo if (i := snv_alt(rec, snv_pos, *x))}
        for r, a in todo:
            i = snv_alt(rec, snv_pos, r, a)
            source[(chrom, snv_pos, r, a)] = "input_vcf" if i else "not_in_input_vcf"
            if i:
                record[(chrom, snv_pos, r, a)] = (rec.POS, rec.REF, rec.ALT[i - 1])
        kept = set(added)
        for r, a in passed:                                 # the ALTs that passed, in this record
            i = snv_alt(rec, snv_pos, r, a)
            if i is None:
                sys.exit(f"{chrom}:{snv_pos} {r}>{a} passed the filters but is not in the joint record at "
                         f"{rec.CHROM}:{rec.POS} {rec.REF}>{','.join(rec.ALT)}")
            kept.add(i)
        from_joint[(chrom, snv_pos)] = (rec, snv_pos - rec.POS, kept, added)
    if rescue:
        n = defaultdict(int)
        for v in source.values():
            n[v] += 1
        logging.info("override: %d listed alleles; %s", len(source), ", ".join(f"{k} {n[k]}" for k in sorted(n)))
    if args.rescue_out:
        with open(args.rescue_out, "w") as fh:
            fh.write("chrom\tpos\tref\talt\tsource\trecord_pos\trecord_ref\trecord_alt\n")
            for (chrom, pos), alleles in rescue.items():
                for r, a in alleles:
                    k = (chrom, pos, r, a)
                    fh.write("\t".join([chrom, str(pos), r, a, source[k], *map(str, record.get(k, (".", ".", ".")))]) + "\n")

    counts = defaultdict(int)
    orig_cols = list(range(len(samples)))
    for (chrom, snv_pos), keys in by_pos.items():
        if (chrom, snv_pos) in from_joint:                  # rebuilt from the joint record below
            continue
        if len(keys) > 1:                                   # two original records meet at one base after atomizing
            counts["skipped"] += 1
            logging.warning("%s:%d has PASS SNVs from %d original records; skipped", chrom, snv_pos, len(keys))
            continue
        _, pos, ref, alts, off = key = keys[0]
        rec = next((r for r in orig(f"{chrom}:{pos}-{pos}")
                    if r.POS == pos and r.REF == ref and tuple(r.ALT) == alts), None)
        if rec is None:
            sys.exit(f"original record {chrom}:{pos} {ref}>{','.join(alts)} not found in {args.orig_vcf}")
        line, n_alleles, het_alt = site_line(rec, off, sites[key], orig_cols)
        print(line)
        counts[f"{n_alleles}_alleles"] += 1
        counts["het_alt_genotypes"] += het_alt
    if from_joint:
        joint_cols = [joint.samples.index(s) for s in samples]
    for rec, off, kept, added in from_joint.values():
        line, n_alleles, het_alt = site_line(rec, off, kept, joint_cols, added)
        print(line)
        counts[f"{n_alleles}_alleles"] += 1
        counts["het_alt_genotypes"] += het_alt
        counts["override_sites"] += 1
    for k in sorted(counts):
        logging.info("%s: %d", k, counts[k])


if __name__ == "__main__":
    main()
