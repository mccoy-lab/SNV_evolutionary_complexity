#!/usr/bin/env python
"""
Check the forcecall output against the simulated truth (tests/make_test_data.py).

Usage: check_e2e.py <individual.grch38.vcf.gz> <individual.grch38.split.vcf.gz> <data dir>

Both the multiallelic VCF written by COMPUTE_GL (after concatenation) and the final split VCF are checked:
  - the alleles are exactly the PASS alleles (a flagged-only site is absent) with the right NCALLERS;
  - every genotype in the multiallelic VCF equals the simulated genotype, with 6 PLs at a triallelic site;
  - allelic depths follow the simulated reads (20 reads per site and clone, alternating between the haplotypes);
  - the split VCF has one record per allele, with the AD of that allele and the reference.
"""
import sys
from collections import Counter
from math import comb
from pathlib import Path

import pysam

READS_PER_HAPLOTYPE = 10      # make_test_data.DEPTH / 2


def read_table(path):
    with open(path) as fh:
        header = next(fh).rstrip('\n').split('\t')
        return [dict(zip(header, line.rstrip('\n').split('\t'))) for line in fh]


def main(multi_vcf, split_vcf, data_dir):
    data = Path(data_dir)
    truth = {}                                   # (contig, pos) -> {ref, alts, genotypes{clone: [bases]}}
    for r in read_table(data / 'truth.tsv'):
        t = truth.setdefault((r['CHROM'], int(r['POS'])), dict(ref=r['REF'], alts=r['ALTS'].split(','), genotypes={}))
        t['genotypes'][r['clone']] = r['genotype'].split('/')
    expected = {}                                # (contig, pos) -> {alt: NCALLERS}
    for r in read_table(data / 'expected_sites.tsv'):
        expected.setdefault((r['CHROM'], int(r['POS'])), {})[r['ALT']] = int(r['NCALLERS'])

    # ---- multiallelic VCF
    seen = set()
    with pysam.VariantFile(multi_vcf) as vcf:
        for rec in vcf:
            locus = (rec.contig, rec.pos)
            assert locus in expected, f'unexpected position {locus}'
            seen.add(locus)
            assert set(rec.alts) == set(expected[locus]), f'{locus}: alts {rec.alts}'
            assert dict(zip(rec.alts, rec.info['NCALLERS'])) == expected[locus], f'{locus}: NCALLERS {rec.info["NCALLERS"]}'
            alleles = (rec.ref,) + tuple(rec.alts)
            for clone, bases in truth[locus]['genotypes'].items():
                call = rec.samples[clone]
                called = Counter(alleles[i] for i in call['GT'])
                assert called == Counter(bases), f'{locus}/{clone}: GT {call["GT"]} -> {called}, simulated {bases}'
                assert call['AD'] == tuple(READS_PER_HAPLOTYPE * bases.count(a) for a in alleles), f'{locus}/{clone}: AD {call["AD"]}'
                assert call['DP'] == sum(call['AD'])
                assert len(call['PL']) == comb(len(alleles) + 1, 2), f'{locus}/{clone}: {len(call["PL"])} PLs'
                assert min(call['PL']) == 0
    assert seen == set(expected), f'positions in the multiallelic VCF: {sorted(seen)}'

    # ---- final split VCF
    n_records = 0
    with pysam.VariantFile(split_vcf) as vcf:
        for rec in vcf:
            n_records += 1
            locus = (rec.contig, rec.pos)
            assert len(rec.alts) == 1 and rec.alts[0] in expected[locus], f'{locus}: alt {rec.alts}'
            assert rec.info['NCALLERS'][0] == expected[locus][rec.alts[0]]
            for clone, bases in truth[locus]['genotypes'].items():
                call = rec.samples[clone]
                want = (READS_PER_HAPLOTYPE * bases.count(rec.ref), READS_PER_HAPLOTYPE * bases.count(rec.alts[0]))
                assert call['AD'] == want, f'{locus}/{rec.alts[0]}/{clone}: AD {call["AD"]}, expected {want}'
                assert len(call['PL']) == 3
    assert n_records == sum(len(v) for v in expected.values()), f'{n_records} records in the split VCF'

    n_clones = len(next(iter(truth.values()))['genotypes'])
    print(f'OK: {len(seen)} positions ({n_records} alleles after split) x {n_clones} clones match the simulated genotypes')


if __name__ == '__main__':
    main(*sys.argv[1:4])
