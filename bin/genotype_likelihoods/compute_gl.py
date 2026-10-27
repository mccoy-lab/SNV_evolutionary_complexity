#!/usr/bin/env python
"""
Genotype likelihoods from force-called pileup counts.

Reads the per-clone counts written by bin/force_call/pileup_counts.py for one scatter interval,
computes per-sample genotype log10-likelihoods for each (possibly multiallelic) site, and writes a
multisample VCF (GT:AD:DP:GQ:PL). Multiallelic records are split downstream by bcftools norm, as for
GATK output.

Model (gl_model = pileup): the per-sample formula of GATK's GenotypeLikelihoodCalculator,

    P(reads | G) = prod_reads [ sum_{a in G} P(read | a) / ploidy ]

over all alleles of the site, with genotypes in VCF order. A read supporting allele a is scored
1-e under a and max(e/3, (1-e) * 10^mismap_floor_log10) under every other allele: the e/3 of the
PairHMM base prior and the cap on the likelihood drop of a read between alleles that GATK applies in
AlleleLikelihoods.normalizeLikelihoods. e = 10^(-Q/10), Q = min(BQ, MQ) squashed to 6 below
`squash_bq_below`, as in PairHMMLikelihoodCalculationEngine. A read supporting a base that is not
in the allele list scores e/3 under every allele (it cancels).

gl_model = ad uses one error rate (gl_epsilon) for all reads.
"""

import argparse
import gzip
import itertools

import numpy as np
import pysam

MIN_USABLE_Q = 6
MAX_GQ = 99
TINY = 1e-300


def parse_hist(text):
    """'30:5,31:2' -> [(30, 5), (31, 2)]; '.' or '' -> []."""
    if text in ('.', ''):
        return []
    return [(int(q), int(n)) for q, n in (item.split(':') for item in text.split(','))]


def error_prob(q):
    return 10.0 ** (-q / 10.0)


def classes_from_hist(allele, hist, squash_below):
    """[(supported allele index or None, error_prob, n_reads)] for one allele's histogram."""
    merged = {}
    for q, n in hist:
        q = MIN_USABLE_Q if q < squash_below else q
        merged[q] = merged.get(q, 0) + n
    return [(allele, error_prob(q), n) for q, n in sorted(merged.items())]


def genotype_order(n_alleles, ploidy):
    """Genotypes (ascending allele-index tuples) in VCF order: 00, 01, 11, 02, 12, 22, 03, ..."""
    genotypes = itertools.combinations_with_replacement(range(n_alleles), ploidy)
    return sorted(genotypes, key=lambda g: tuple(sorted(g, reverse=True)))


def genotype_log10_likelihoods(classes, n_alleles, ploidy, floor_log10):
    """
    classes: [(supported allele index, or None for a base outside the allele list, error_prob, n_reads)].
    Returns (genotypes, log10 P(reads | genotype)) with genotypes in VCF order.
    """
    floor = 10.0 ** floor_log10
    genotypes = genotype_order(n_alleles, ploidy)
    fractions = np.array([[g.count(b) / ploidy for b in range(n_alleles)] for g in genotypes])

    result = np.zeros(len(genotypes))
    for allele, e, n in classes:
        if allele is None:
            p = np.full(n_alleles, e / 3.0)
        else:
            p = np.full(n_alleles, max(e / 3.0, (1.0 - e) * floor))
            p[allele] = 1.0 - e
        result += n * np.log10(np.maximum(fractions @ p, TINY))
    return genotypes, result


def sample_genotype(row, n_alleles, args):
    """Compute (GT, AD, DP, GQ, PL) for one sample at one site from a counts row (None = no reads)."""
    n_genotypes = len(genotype_order(n_alleles, args.ploidy))
    no_call = ((None,) * args.ploidy, (0,) * n_alleles, 0, 0, (0,) * n_genotypes)
    if row is None:
        return no_call

    ad = tuple(int(x) for x in row['AD'].split(','))
    n_other = int(row['N_OTH'])
    dp = sum(ad) + n_other
    if sum(ad) == 0:        # no read supports any allele of the site: nothing to genotype
        return (None,) * args.ploidy, ad, dp, 0, (0,) * n_genotypes

    if args.gl_model == 'pileup':
        hists = [parse_hist(h) for h in row['QH'].split(';')]
        classes = [c for a, h in enumerate(hists) for c in classes_from_hist(a, h, args.squash_bq_below)]
        classes += classes_from_hist(None, parse_hist(row['QH_OTH']), args.squash_bq_below)
    else:
        e = args.gl_epsilon
        classes = [(a, e, n) for a, n in enumerate(ad) if n]
        if n_other:
            classes.append((None, e, n_other))

    genotypes, ll = genotype_log10_likelihoods(classes, n_alleles, args.ploidy, args.mismap_floor_log10)
    pl = np.rint(-10.0 * (ll - ll.max())).astype(int)
    best = int(np.argmin(pl))                  # ties resolve to the first genotype in VCF order
    gq = int(min(MAX_GQ, np.sort(pl)[1]))
    return genotypes[best], ad, dp, gq, tuple(int(x) for x in pl)


def load_counts(path):
    counts = {}
    with gzip.open(path, 'rt') as fh:
        header = fh.readline().rstrip('\n').split('\t')
        for line in fh:
            row = dict(zip(header, line.rstrip('\n').split('\t')))
            counts[(row['CHROM'], int(row['POS']), row['REF'], row['ALT'])] = row
    return counts


def read_fai(path):
    with open(path) as fh:
        for line in fh:
            name, length = line.split('\t')[:2]
            yield name, int(length)


def build_header(fai, samples):
    header = pysam.VariantHeader()
    for name, length in read_fai(fai):
        header.contigs.add(name, length=length)
    header.info.add('NCALLERS', 'A', 'Integer', 'Number of existing call sets in which the allele passes the filter')
    header.info.add('AC', 'A', 'Integer', 'Allele count in called genotypes')
    header.info.add('AN', 1, 'Integer', 'Total number of alleles in called genotypes')
    header.info.add('AF', 'A', 'Float', 'Allele frequency among called genotypes')
    header.info.add('DP', 1, 'Integer', 'Total depth over samples (force-called pileup)')
    header.formats.add('GT', 1, 'String', 'Genotype')
    header.formats.add('AD', 'R', 'Integer', 'Allelic depths for the ref and alt alleles in the order listed')
    header.formats.add('DP', 1, 'Integer', 'Read depth (force-called pileup, after read filters)')
    header.formats.add('GQ', 1, 'Integer', 'Genotype Quality')
    header.formats.add('PL', 'G', 'Integer', 'Normalized, Phred-scaled likelihoods for genotypes as defined in the VCF specification')
    for sample in samples:
        header.add_sample(sample)
    return header


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--sites', required=True, help='sites VCF for this interval (one record per position, INFO/NCALLERS=A)')
    ap.add_argument('--manifest', required=True, help='TSV: clone<TAB>counts.tsv.gz')
    ap.add_argument('--fai', required=True)
    ap.add_argument('--out', required=True, help='output VCF (.vcf.gz)')
    ap.add_argument('--ploidy', type=int, default=2)
    ap.add_argument('--gl-model', choices=['pileup', 'ad'], default='pileup')
    ap.add_argument('--gl-epsilon', type=float, default=1e-3)
    ap.add_argument('--mismap-floor-log10', type=float, default=-4.5)
    ap.add_argument('--squash-bq-below', type=int, default=18)
    args = ap.parse_args()

    manifest = {}
    with open(args.manifest) as fh:
        for line in fh:
            if line.strip():
                clone, path = line.rstrip('\n').split('\t')
                manifest[clone] = path
    samples = sorted(manifest)
    counts = {s: load_counts(manifest[s]) for s in samples}

    header = build_header(args.fai, samples)
    with pysam.VariantFile(args.sites) as sites, pysam.VariantFile(args.out, 'wz', header=header) as out:
        for site in sites:
            n_alleles = 1 + len(site.alts)
            key = (site.chrom, site.pos, site.ref, ','.join(site.alts))
            rec = out.new_record(contig=site.chrom, start=site.start, stop=site.stop,
                                 alleles=(site.ref,) + tuple(site.alts))
            rec.info['NCALLERS'] = tuple(int(x) for x in site.info.get('NCALLERS', (0,) * len(site.alts)))

            allele_counts = [0] * n_alleles
            an = dp_total = 0
            for sample in samples:
                gt, ad, dp, gq, pl = sample_genotype(counts[sample].get(key), n_alleles, args)
                call = rec.samples[sample]
                call['GT'] = gt
                call['AD'] = ad
                call['DP'] = dp
                call['GQ'] = gq
                call['PL'] = pl
                dp_total += dp
                if gt[0] is not None:
                    an += len(gt)
                    for allele in gt:
                        allele_counts[allele] += 1
            rec.info['AC'] = tuple(allele_counts[1:])
            rec.info['AN'] = an
            rec.info['DP'] = dp_total
            if an:
                rec.info['AF'] = tuple(c / an for c in allele_counts[1:])
            out.write(rec)


if __name__ == '__main__':
    main()
