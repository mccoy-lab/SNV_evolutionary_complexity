#!/usr/bin/env python
"""
Force-call a list of SNV sites in one BAM by direct pileup counting.

The sites VCF has one (possibly multiallelic) record per position: REF and one or more ALTs. For
each record the reads are assigned to REF, to each ALT, or to "other" (any other A/C/G/T), and for
every allele (and for "other") a histogram of the read quality Q = min(base quality, mapping
quality) is kept. The histograms are what bin/genotype_likelihoods/compute_gl.py needs to
reproduce the per-read likelihood model exactly, for any number of alleles.

Output columns: CHROM POS REF ALT DP AD QH N_OTH QH_OTH
  ALT      comma-separated ALT alleles, as in the sites VCF
  DP       reads used (all alleles + other)
  AD       reads per allele, REF first: 'n_ref,n_alt1,n_alt2'
  QH       quality histogram per allele, in the same order, separated by ';':
           'q:n,q:n;q:n;.'  ('.' = no reads)
  N_OTH    reads supporting a base that is not in the allele list
  QH_OTH   their quality histogram
"""

import argparse
import gzip

import pysam

MAX_Q = 93
MQ_NOT_AVAILABLE = 255
DEFAULT_EXCLUDE_FLAGS = 0x4 | 0x100 | 0x200 | 0x400 | 0x800   # unmapped, secondary, QC-fail, duplicate, supplementary
BASES = 'ACGT'


def format_hist(hist):
    if not hist:
        return '.'
    return ','.join(f'{q}:{n}' for q, n in sorted(hist.items()))


def read_quality(base_quality, mapping_quality):
    """Q = min(BQ, MQ); a mapping quality of 255 means 'not available' and is ignored."""
    q = base_quality if mapping_quality == MQ_NOT_AVAILABLE else min(base_quality, mapping_quality)
    return min(q, MAX_Q)


def count_site(bam, chrom, pos, alleles, min_mq, min_bq, exclude_flags, ignore_overlaps):
    """
    Pileup counts at a 1-based position for alleles = [ref, alt1, alt2, ...] (single bases).
    Returns (hists, hist_other): one {Q: n_reads} dict per allele, and one for other bases.
    """
    index = {a: i for i, a in enumerate(alleles)}
    hists = [{} for _ in alleles]
    hist_other = {}
    for column in bam.pileup(chrom, pos - 1, pos, truncate=True, stepper='nofilter',
                             min_base_quality=0, min_mapping_quality=0, max_depth=1_000_000,
                             ignore_overlaps=ignore_overlaps, ignore_orphans=False,
                             multiple_iterators=False):
        for pileup_read in column.pileups:
            if pileup_read.is_del or pileup_read.is_refskip or pileup_read.query_position is None:
                continue
            read = pileup_read.alignment
            if read.flag & exclude_flags:
                continue
            if read.mapping_quality < min_mq:
                continue
            bq = read.query_qualities[pileup_read.query_position]
            if bq < min_bq:
                continue
            base = read.query_sequence[pileup_read.query_position].upper()
            if base not in BASES:
                continue
            i = index.get(base)
            hist = hist_other if i is None else hists[i]
            q = read_quality(bq, read.mapping_quality)
            hist[q] = hist.get(q, 0) + 1
    return hists, hist_other


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--bam', required=True)
    ap.add_argument('--sites', required=True, help='VCF(.gz) of SNV sites, one record per position')
    ap.add_argument('--out', required=True, help='output counts.tsv.gz')
    ap.add_argument('--min-mq', type=int, default=0)
    ap.add_argument('--min-bq', type=int, default=0)
    ap.add_argument('--exclude-flags', type=int, default=DEFAULT_EXCLUDE_FLAGS)
    ap.add_argument('--no-ignore-overlaps', action='store_true',
                    help='count both mates where a pair overlaps the site (default: count once)')
    args = ap.parse_args()

    with pysam.AlignmentFile(args.bam, 'rb') as bam, pysam.VariantFile(args.sites) as sites, \
            gzip.open(args.out, 'wt') as out:
        out.write('CHROM\tPOS\tREF\tALT\tDP\tAD\tQH\tN_OTH\tQH_OTH\n')
        for site in sites:
            alleles = [a.upper() for a in (site.ref,) + tuple(site.alts)]
            if any(len(a) != 1 or a not in BASES for a in alleles):
                raise SystemExit(f'{site.chrom}:{site.pos} {alleles}: only SNV sites are supported')
            hists, hist_other = count_site(bam, site.chrom, site.pos, alleles, args.min_mq, args.min_bq,
                                           args.exclude_flags, not args.no_ignore_overlaps)
            ad = [sum(h.values()) for h in hists]
            n_oth = sum(hist_other.values())
            out.write('\t'.join([
                site.chrom, str(site.pos), alleles[0], ','.join(alleles[1:]),
                str(sum(ad) + n_oth),
                ','.join(map(str, ad)),
                ';'.join(format_hist(h) for h in hists),
                str(n_oth), format_hist(hist_other),
            ]) + '\n')


if __name__ == '__main__':
    main()
