#!/usr/bin/env python
"""
Build a tiny synthetic dataset for the forcecall entry.

  <outdir>/ref/ref.fa                    25 contigs (1-22, X, Y, MT), 2 kb each
  <outdir>/bams/<clone>.sample.dupmarked.bam   3 clones, 20 reads per site (reads alternate between the two haplotypes)
  <outdir>/calls/<clone>.v1.caveman_c.flag.vcf.gz   CaVEMan-like per-clone calls, one ALT per record
  <outdir>/truth.tsv                     simulated genotype (as bases) per site and clone
  <outdir>/expected_sites.tsv            the alleles expected in the union site list, with NCALLERS

Sites (genotypes as allele indices, 0 = REF):

  site  locus     alts  c1    c2    c3    PASS calls
  A     1:500     1     0/1   0/1   0/0   c1 (alt1), c2 (alt1)
  B     1:1500    1     0/1   0/0   0/0   c1 (alt1)
  C     2:800     1     0/0   1/1   0/0   c2 (alt1)
  D     X:300     1     0/1   0/0   0/0   c1 flagged VUM only -> not in the site list
  E     1:1000    2     0/1   0/2   1/2   c1 (alt1), c2 (alt2): a multiallelic position; c3 carries both alts
"""

import argparse
import random
from pathlib import Path

import pysam

CONTIGS = [str(i) for i in range(1, 23)] + ['X', 'Y', 'MT']
LENGTH = 2000
READ_LEN = 50
DEPTH = 20
BQ = 35
MQ = 60
CLONES = ['c1', 'c2', 'c3']

# name: (locus, n_alts, genotype per clone, calls per clone as [(alt index, FILTER)])
SITES = {
    'A': (('1', 500), 1, {'c1': (0, 1), 'c2': (0, 1), 'c3': (0, 0)}, {'c1': [(1, 'PASS')], 'c2': [(1, 'PASS')]}),
    'B': (('1', 1500), 1, {'c1': (0, 1), 'c2': (0, 0), 'c3': (0, 0)}, {'c1': [(1, 'PASS')]}),
    'C': (('2', 800), 1, {'c1': (0, 0), 'c2': (1, 1), 'c3': (0, 0)}, {'c2': [(1, 'PASS')]}),
    'D': (('X', 300), 1, {'c1': (0, 1), 'c2': (0, 0), 'c3': (0, 0)}, {'c1': [(1, 'VUM')]}),
    'E': (('1', 1000), 2, {'c1': (0, 1), 'c2': (0, 2), 'c3': (1, 2)}, {'c1': [(1, 'PASS')], 'c2': [(2, 'PASS')]}),
}


def write_reference(path, rng):
    path.parent.mkdir(parents=True, exist_ok=True)
    seqs = {c: ''.join(rng.choice('ACGT') for _ in range(LENGTH)) for c in CONTIGS}
    with open(path, 'w') as fh:
        for c, s in seqs.items():
            fh.write(f'>{c}\n')
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + '\n')
    return seqs


def pick_alleles(ref, n_alts, rng):
    others = [b for b in 'ACGT' if b != ref]
    rng.shuffle(others)
    return [ref] + others[:n_alts]


def write_bams(outdir, seqs, sites, rng):
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': c, 'LN': LENGTH} for c in CONTIGS]}
    for clone in CLONES:
        reads = []
        for name, site in sites.items():
            (contig, pos), alleles, gts = site['locus'], site['alleles'], site['gts']
            for r in range(DEPTH):
                base = alleles[gts[clone][r % 2]]
                start0 = rng.randint(max(0, pos - READ_LEN), min(pos - 1, LENGTH - READ_LEN))
                seq = list(seqs[contig][start0:start0 + READ_LEN])
                seq[pos - 1 - start0] = base
                read = pysam.AlignedSegment()
                read.query_name = f'{clone}_{name}_{r}'
                read.query_sequence = ''.join(seq)
                read.flag = 0
                read.reference_id = CONTIGS.index(contig)
                read.reference_start = start0
                read.mapping_quality = MQ
                read.cigar = [(0, READ_LEN)]
                read.query_qualities = pysam.qualitystring_to_array(chr(33 + BQ) * READ_LEN)
                reads.append(read)
        reads.sort(key=lambda r: (r.reference_id, r.reference_start))
        path = str(outdir / 'bams' / f'{clone}.sample.dupmarked.bam')
        with pysam.AlignmentFile(path, 'wb', header=header) as out:
            for read in reads:
                out.write(read)


def write_calls(outdir, sites):
    calls = outdir / 'calls'
    calls.mkdir(parents=True, exist_ok=True)
    for clone in CLONES:
        lines = ['##fileformat=VCFv4.1']
        lines += [f'##contig=<ID={c},assembly=NCBI37,length={LENGTH}>' for c in CONTIGS]
        lines += ['##FILTER=<ID=PASS,Description="All filters passed">',
                  '##FILTER=<ID=VUM,Description="Present in the unmatched normal panel">',
                  '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO']
        records = []
        for site in sites.values():
            contig, pos = site['locus']
            for alt_index, flt in site['calls'].get(clone, []):
                records.append((CONTIGS.index(contig), pos, alt_index,
                                f'{contig}\t{pos}\t.\t{site["alleles"][0]}\t{site["alleles"][alt_index]}\t.\t{flt}\t.'))
        lines += [r[3] for r in sorted(records)]
        path = calls / f'{clone}.v1.caveman_c.flag.vcf'
        path.write_text('\n'.join(lines) + '\n')
        pysam.tabix_compress(str(path), str(path) + '.gz', force=True)
        pysam.tabix_index(str(path) + '.gz', preset='vcf', force=True)
        path.unlink()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--outdir', required=True)
    ap.add_argument('--seed', type=int, default=1)
    args = ap.parse_args()

    outdir = Path(args.outdir)
    (outdir / 'bams').mkdir(parents=True, exist_ok=True)
    rng = random.Random(args.seed)
    seqs = write_reference(outdir / 'ref' / 'ref.fa', rng)

    sites = {}
    for name, (locus, n_alts, gts, calls) in SITES.items():
        contig, pos = locus
        sites[name] = dict(locus=locus, alleles=pick_alleles(seqs[contig][pos - 1], n_alts, rng), gts=gts, calls=calls)
    write_bams(outdir, seqs, sites, rng)
    write_calls(outdir, sites)

    with open(outdir / 'truth.tsv', 'w') as fh:
        fh.write('site\tCHROM\tPOS\tREF\tALTS\tclone\tgenotype\n')
        for name, s in sites.items():
            for clone in CLONES:
                gt = '/'.join(s['alleles'][i] for i in s['gts'][clone])
                fh.write(f'{name}\t{s["locus"][0]}\t{s["locus"][1]}\t{s["alleles"][0]}\t{",".join(s["alleles"][1:])}\t{clone}\t{gt}\n')

    # alleles expected in the union site list: PASS in >= 1 clone, with the number of clones that call them
    with open(outdir / 'expected_sites.tsv', 'w') as fh:
        fh.write('site\tCHROM\tPOS\tREF\tALT\tNCALLERS\n')
        for name, s in sites.items():
            n_callers = {}
            for clone_calls in s['calls'].values():
                for alt_index, flt in clone_calls:
                    if flt == 'PASS':
                        n_callers[alt_index] = n_callers.get(alt_index, 0) + 1
            for alt_index, n in n_callers.items():
                fh.write(f'{name}\t{s["locus"][0]}\t{s["locus"][1]}\t{s["alleles"][0]}\t{s["alleles"][alt_index]}\t{n}\n')


if __name__ == '__main__':
    main()
