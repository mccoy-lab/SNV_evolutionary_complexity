import gzip
import importlib.util
import subprocess
import sys
from pathlib import Path

import pysam
import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('pileup_counts', ROOT / 'bin/force_call/pileup_counts.py')
pc = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pc)

READ_LEN = 20
SITE = 110   # 1-based; reads start at 101 (1-based) so the site is query position 9


def make_read(name, start0, seq, bq, mq=60, flag=0, cigar=None):
    r = pysam.AlignedSegment()
    r.query_name = name
    r.query_sequence = seq
    r.flag = flag
    r.reference_id = 0
    r.reference_start = start0
    r.mapping_quality = mq
    r.cigar = cigar or [(0, len(seq))]
    r.query_qualities = pysam.qualitystring_to_array(chr(33 + bq) * len(seq))
    return r


def seq_with(base, pos=9, length=READ_LEN, fill='A'):
    s = [fill] * length
    s[pos] = base
    return ''.join(s)


@pytest.fixture
def bam_path(tmp_path):
    header = {'HD': {'VN': '1.6', 'SO': 'coordinate'}, 'SQ': [{'SN': '1', 'LN': 1000}]}
    reads = []
    # 5 REF (A) reads, Q30, MQ60
    reads += [make_read(f'ref{i}', 100, seq_with('A'), 30) for i in range(5)]
    # 3 ALT (T) reads: two at Q40/MQ60 -> Q40; one Q40 with MQ 20 -> Q20
    reads += [make_read(f'alt{i}', 100, seq_with('T'), 40) for i in range(2)]
    reads += [make_read('alt_lowmq', 100, seq_with('T'), 40, mq=20)]
    # second alt (G)
    reads += [make_read('alt2', 100, seq_with('G'), 25)]
    # a base that is in no allele list (C)
    reads += [make_read('oth', 100, seq_with('C'), 28)]
    # excluded: duplicate, secondary
    reads += [make_read('dup', 100, seq_with('T'), 40, flag=0x400)]
    reads += [make_read('sec', 100, seq_with('T'), 40, flag=0x100)]
    # N base is ignored
    reads += [make_read('nbase', 100, seq_with('N'), 40)]
    # deletion over the site: 9M2D9M -> query has no base at the site
    reads += [make_read('del', 100, 'A' * 18, 30, cigar=[(0, 9), (2, 2), (0, 9)])]
    # MQ 255 (not available) -> Q = BQ
    reads += [make_read('mq255', 100, seq_with('A'), 33, mq=255)]
    reads.sort(key=lambda r: r.reference_start)

    path = str(tmp_path / 't.bam')
    with pysam.AlignmentFile(path, 'wb', header=header) as out:
        for r in reads:
            out.write(r)
    pysam.index(path)
    return path


def count(bam_path, alleles, pos=SITE, **kw):
    params = dict(min_mq=0, min_bq=0, exclude_flags=pc.DEFAULT_EXCLUDE_FLAGS, ignore_overlaps=True)
    params.update(kw)
    with pysam.AlignmentFile(bam_path) as bam:
        return pc.count_site(bam, '1', pos, alleles, **params)


def test_biallelic_counts_and_quality_histograms(bam_path):
    hists, other = count(bam_path, ['A', 'T'])
    assert hists[0] == {30: 5, 33: 1}       # 5 normal + the MQ255 read scored by BQ only
    assert hists[1] == {40: 2, 20: 1}       # MQ 20 caps the quality of one read; dup/secondary dropped
    assert other == {25: 1, 28: 1}          # G and C reads; the N base is ignored, the deletion read contributes nothing


def test_multiallelic_assigns_each_base_to_its_allele(bam_path):
    hists, other = count(bam_path, ['A', 'T', 'G'])
    assert [sum(h.values()) for h in hists] == [6, 3, 1]
    assert hists[2] == {25: 1}
    assert other == {28: 1}                 # only the C read is outside the allele list


def test_allele_order_follows_the_list(bam_path):
    hists, _ = count(bam_path, ['A', 'G', 'T'])
    assert [sum(h.values()) for h in hists] == [6, 1, 3]


def test_min_mq_filter(bam_path):
    hists, _ = count(bam_path, ['A', 'T'], min_mq=30)
    assert hists[1] == {40: 2}


def test_min_bq_filter(bam_path):
    hists, other = count(bam_path, ['A', 'T'], min_bq=31)
    assert hists[0] == {33: 1} and other == {}


def test_uncovered_site_is_empty(bam_path):
    hists, other = count(bam_path, ['A', 'T'], pos=500)
    assert hists == [{}, {}] and other == {}


def test_format_hist():
    assert pc.format_hist({}) == '.'
    assert pc.format_hist({31: 2, 30: 5}) == '30:5,31:2'


def test_cli_writes_multiallelic_counts_file(bam_path, tmp_path):
    sites = tmp_path / 'sites.vcf'
    sites.write_text('##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n'
                     '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
                     f'1\t{SITE}\t.\tA\tT,G\t.\t.\t.\n1\t500\t.\tA\tT\t.\t.\t.\n')
    out = tmp_path / 'counts.tsv.gz'
    subprocess.run([sys.executable, str(ROOT / 'bin/force_call/pileup_counts.py'), '--bam', bam_path,
                    '--sites', str(sites), '--out', str(out)], check=True)
    lines = gzip.open(out, 'rt').read().strip().split('\n')
    cols = lines[0].split('\t')
    first = dict(zip(cols, lines[1].split('\t')))
    assert (first['REF'], first['ALT'], first['AD'], first['N_OTH'], first['DP']) == ('A', 'T,G', '6,3,1', '1', '11')
    assert first['QH'] == '30:5,33:1;20:1,40:2;25:1' and first['QH_OTH'] == '28:1'
    second = dict(zip(cols, lines[2].split('\t')))
    assert second['DP'] == '0' and second['AD'] == '0,0' and second['QH'] == '.;.'


def test_indel_site_is_rejected(bam_path, tmp_path):
    sites = tmp_path / 'sites.vcf'
    sites.write_text('##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n'
                     '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t110\t.\tAC\tA\t.\t.\t.\n')
    res = subprocess.run([sys.executable, str(ROOT / 'bin/force_call/pileup_counts.py'), '--bam', bam_path,
                          '--sites', str(sites), '--out', str(tmp_path / 'o.tsv.gz')])
    assert res.returncode != 0
