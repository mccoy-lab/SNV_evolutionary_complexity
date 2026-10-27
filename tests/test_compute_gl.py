import argparse
import gzip
import importlib.util
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pysam
import pytest

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location('compute_gl', ROOT / 'bin/genotype_likelihoods/compute_gl.py')
gl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(gl)


def args(**kw):
    base = dict(ploidy=2, gl_model='pileup', gl_epsilon=1e-3, mismap_floor_log10=-4.5, squash_bq_below=18)
    base.update(kw)
    return argparse.Namespace(**base)


def row(ad, qh, n_oth=0, qh_oth='.'):
    """ad: [n_ref, n_alt1, ...]; qh: per-allele histograms."""
    return dict(AD=','.join(map(str, ad)), QH=';'.join(qh), N_OTH=n_oth, QH_OTH=qh_oth)


def biallelic(n_ref, n_alt, q_ref='.', q_alt='.', **kw):
    return row([n_ref, n_alt], [q_ref, q_alt], **kw)


# ---- genotype order -------------------------------------------------------------------------------

def test_diploid_order_matches_vcf_formula():
    """VCF spec: index of genotype j/k (j <= k) is k(k+1)/2 + j."""
    order = gl.genotype_order(5, 2)
    for i, (j, k) in enumerate(order):
        assert i == k * (k + 1) // 2 + j


def test_triploid_order():
    assert gl.genotype_order(3, 3) == [(0, 0, 0), (0, 0, 1), (0, 1, 1), (1, 1, 1), (0, 0, 2),
                                       (0, 1, 2), (1, 1, 2), (0, 2, 2), (1, 2, 2), (2, 2, 2)]


def test_genotype_counts():
    assert len(gl.genotype_order(4, 2)) == 10 and len(gl.genotype_order(3, 4)) == 15


# ---- histograms ------------------------------------------------------------------------------------

def test_parse_hist():
    assert gl.parse_hist('.') == []
    assert gl.parse_hist('30:5,31:2') == [(30, 5), (31, 2)]


def test_squash_low_quality_to_6():
    classes = gl.classes_from_hist(1, [(3, 2), (17, 1), (18, 4), (40, 1)], squash_below=18)
    assert classes == [(1, 10 ** -0.6, 3), (1, 10 ** -1.8, 4), (1, 10 ** -4.0, 1)]


# ---- biallelic behaviour ---------------------------------------------------------------------------

def test_hom_ref_ten_reads_q30():
    """10 REF reads at Q30: hom-ref PL 0; het and hom-alt follow from the formulas by hand."""
    e = 1e-3
    p_ref, p_alt_given_ref = 1 - e, max(e / 3, (1 - e) * 10 ** -4.5)
    ll_ref = 10 * math.log10(p_ref)
    ll_het = 10 * math.log10(0.5 * p_ref + 0.5 * p_alt_given_ref)
    ll_alt = 10 * math.log10(p_alt_given_ref)

    gt, ad, dp, gq, pl = gl.sample_genotype(biallelic(10, 0, '30:10'), 2, args())
    assert gt == (0, 0) and ad == (10, 0) and dp == 10
    assert pl == (0, round(-10 * (ll_het - ll_ref)), round(-10 * (ll_alt - ll_ref)))
    assert gq == min(99, pl[1])


def test_het_call_balanced():
    gt, ad, dp, gq, pl = gl.sample_genotype(biallelic(6, 6, '35:6', '35:6'), 2, args())
    assert gt == (0, 1) and pl[1] == 0 and pl[0] > 20 and pl[2] > 20 and gq == 99


def test_hom_alt_call():
    gt, *_ = gl.sample_genotype(biallelic(0, 12, '.', '35:12'), 2, args())
    assert gt == (1, 1)


def test_no_row_is_no_call():
    gt, ad, dp, gq, pl = gl.sample_genotype(None, 2, args())
    assert gt == (None, None) and ad == (0, 0) and dp == 0 and gq == 0 and pl == (0, 0, 0)


def test_only_unlisted_bases_is_no_call():
    """Reads exist but none supports an allele of the site: ./. with GQ 0, not a made-up 0/0."""
    gt, ad, dp, gq, pl = gl.sample_genotype(biallelic(0, 0, '.', '.', n_oth=5, qh_oth='30:5'), 2, args())
    assert gt == (None, None) and ad == (0, 0) and dp == 5 and gq == 0 and pl == (0, 0, 0)


def test_mismap_floor_caps_penalty_of_a_very_high_quality_read():
    """
    The floor binds only when e/3 < 10^-4.5 (Q > ~40). A single Q60 ALT read: without the floor
    hom-ref is penalised by log10(e/3) = -6.48 (PL 65); with it by -4.5 (PL 45), as in GATK's
    AlleleLikelihoods.normalizeLikelihoods.
    """
    capped = gl.sample_genotype(biallelic(0, 1, '.', '60:1'), 2, args())[4]
    uncapped = gl.sample_genotype(biallelic(0, 1, '.', '60:1'), 2, args(mismap_floor_log10=-30.0))[4]
    assert capped[0] == 45 and uncapped[0] == 65


def test_floor_does_not_bind_at_q40():
    capped = gl.sample_genotype(biallelic(0, 1, '.', '40:1'), 2, args())[4]
    uncapped = gl.sample_genotype(biallelic(0, 1, '.', '40:1'), 2, args(mismap_floor_log10=-30.0))[4]
    assert capped == uncapped


def test_ad_model_matches_pileup_when_all_quality_equal():
    a = gl.sample_genotype(biallelic(8, 4, '30:8', '30:4'), 2, args(gl_model='pileup', squash_bq_below=0))
    b = gl.sample_genotype(biallelic(8, 4, '30:8', '30:4'), 2, args(gl_model='ad', gl_epsilon=1e-3))
    assert a == b


def test_other_reads_do_not_change_pl():
    without = gl.sample_genotype(biallelic(8, 4, '30:8', '30:4'), 2, args())[4]
    with_oth = gl.sample_genotype(biallelic(8, 4, '30:8', '30:4', n_oth=2, qh_oth='30:2'), 2, args())[4]
    assert without == with_oth


def test_triploid_has_four_genotypes():
    _, _, _, _, pl = gl.sample_genotype(biallelic(6, 6, '35:6', '35:6'), 2, args(ploidy=3))
    assert len(pl) == 4


# ---- multiallelic behaviour ------------------------------------------------------------------------

def gatk_reference(reads, n_alleles, ploidy, floor_log10=-4.5, squash_below=18):
    """
    Independent re-implementation of the structure of GATK's GenotypeLikelihoodCalculator: an explicit
    per-read log10 likelihood matrix [allele][read], then per genotype
    sum_reads log10(sum_alleles count * P(read|allele) / ploidy) in rescaled non-log space.
    reads: list of (supported allele or None, Q).
    """
    floor = 10 ** floor_log10
    matrix = np.zeros((n_alleles, len(reads)))
    for r, (allele, q) in enumerate(reads):
        e = 10 ** (-(6 if q < squash_below else q) / 10)
        for b in range(n_alleles):
            if allele is None:
                p = e / 3
            elif b == allele:
                p = 1 - e
            else:
                p = max(e / 3, (1 - e) * floor)
            matrix[b, r] = math.log10(p)

    maxima = matrix.max(axis=0)                      # per-read rescaling, as rescaledNonLogLikelihoods
    linear = 10 ** (matrix - maxima)
    out = []
    for g in gl.genotype_order(n_alleles, ploidy):
        per_read = sum(g.count(b) * linear[b] for b in set(g))
        out.append(np.sum(np.log10(per_read)) - len(reads) * math.log10(ploidy) + maxima.sum())
    return np.array(out)


def reads_from(spec_):
    """[(allele, q, n)] -> explicit read list"""
    return [(a, q) for a, q, n in spec_ for _ in range(n)]


@pytest.mark.parametrize('ploidy,n_alleles', [(2, 3), (2, 4), (3, 3)])
def test_matches_gatk_structure_reference(ploidy, n_alleles):
    spec_ = [(0, 30, 7), (1, 35, 4), (2, 33, 3), (0, 12, 2), (1, 41, 1), (2, 60, 1)]
    if n_alleles == 4:
        spec_ += [(3, 28, 2)]
    reads = reads_from(spec_)

    classes = []
    for allele, q, n in spec_:
        classes += gl.classes_from_hist(allele, [(q, n)], 18)
    genotypes, ll = gl.genotype_log10_likelihoods(classes, n_alleles, ploidy, -4.5)

    expected = gatk_reference(reads, n_alleles, ploidy)
    assert genotypes == gl.genotype_order(n_alleles, ploidy)
    assert np.allclose(ll, expected, atol=1e-9)


def test_unlisted_base_is_equal_across_genotypes_multiallelic():
    spec_ = [(0, 30, 5), (1, 30, 5), (2, 30, 2)]
    base = gl.genotype_log10_likelihoods(
        [c for a, q, n in spec_ for c in gl.classes_from_hist(a, [(q, n)], 18)], 3, 2, -4.5)[1]
    with_other = gl.genotype_log10_likelihoods(
        [c for a, q, n in spec_ for c in gl.classes_from_hist(a, [(q, n)], 18)]
        + gl.classes_from_hist(None, [(30, 4)], 18), 3, 2, -4.5)[1]
    assert np.allclose(with_other - with_other.max(), base - base.max())


def triallelic(n0, n1, n2, q=35):
    return row([n0, n1, n2], [f'{q}:{n}' if n else '.' for n in (n0, n1, n2)])


def test_het_with_two_alts_is_called_1_2():
    """A clone carrying both alts (G/T/A site, genotype T/A): 1/2 with 6 PLs."""
    gt, ad, dp, gq, pl = gl.sample_genotype(triallelic(0, 10, 10), 3, args())
    assert gt == (1, 2) and ad == (0, 10, 10) and len(pl) == 6 and pl[4] == 0     # index 4 = 1/2


def test_ref_alt1_het_at_triallelic_site():
    gt, ad, dp, gq, pl = gl.sample_genotype(triallelic(10, 10, 0), 3, args())
    assert gt == (0, 1) and pl[1] == 0 and gq == 99


def test_ref_alt2_het_at_triallelic_site():
    gt, *_ = gl.sample_genotype(triallelic(10, 0, 10), 3, args())
    assert gt == (0, 2)


def test_third_allele_with_no_reads_reduces_to_biallelic():
    """The 0/0, 0/1, 1/1 PLs of a triallelic site with no reads for allele 2 equal the biallelic PLs."""
    tri = gl.sample_genotype(triallelic(6, 6, 0), 3, args())[4]
    bi = gl.sample_genotype(biallelic(6, 6, '35:6', '35:6'), 2, args())[4]
    assert (tri[0], tri[1], tri[2]) == bi


def test_third_allele_reads_change_ref_alt_pls():
    """With reads on a third allele, the 0/1 genotype is penalised vs a 1/2 genotype: the full likelihood matters."""
    tri = gl.sample_genotype(triallelic(5, 5, 5), 3, args())[4]
    assert min(tri) == 0 and tri.index(0) in (1, 3, 4)    # not hom, not 2/2


# ---- end to end through the CLI --------------------------------------------------------------------

def test_vcf_roundtrip_multiallelic(tmp_path):
    fai = tmp_path / 'ref.fa.fai'
    fai.write_text('1\t1000\t0\t0\t0\n')

    sites = tmp_path / 'sites.vcf'
    sites.write_text(
        '##fileformat=VCFv4.2\n##contig=<ID=1,length=1000>\n'
        '##INFO=<ID=NCALLERS,Number=A,Type=Integer,Description="n">\n'
        '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t100\t.\tC\tT,G\t.\t.\tNCALLERS=3,1\n')
    header = 'CHROM\tPOS\tREF\tALT\tDP\tAD\tQH\tN_OTH\tQH_OTH\n'
    data = {'c1': ('16', '6,10,0', '35:6;35:10;.'),          # C/T
            'c2': ('20', '0,10,10', '.;35:10;35:10'),        # T/G
            'c3': ('12', '12,0,0', '35:12;.;.')}             # C/C
    for clone, (dp, ad, qh) in data.items():
        with gzip.open(tmp_path / f'{clone}.tsv.gz', 'wt') as fh:
            fh.write(header + f'1\t100\tC\tT,G\t{dp}\t{ad}\t{qh}\t0\t.\n')
    (tmp_path / 'manifest.tsv').write_text(''.join(f'{c}\t{tmp_path}/{c}.tsv.gz\n' for c in ['c3', 'c1', 'c2']))

    out = tmp_path / 'out.vcf.gz'
    subprocess.run([sys.executable, str(ROOT / 'bin/genotype_likelihoods/compute_gl.py'),
                    '--sites', str(sites), '--manifest', str(tmp_path / 'manifest.tsv'),
                    '--fai', str(fai), '--out', str(out)], check=True)

    with pysam.VariantFile(str(out)) as vcf:
        assert list(vcf.header.samples) == ['c1', 'c2', 'c3']
        rec = next(iter(vcf))
        assert (rec.contig, rec.pos, rec.ref, rec.alts) == ('1', 100, 'C', ('T', 'G'))
        assert rec.samples['c1']['GT'] == (0, 1)
        assert rec.samples['c2']['GT'] == (1, 2)
        assert rec.samples['c3']['GT'] == (0, 0)
        assert rec.samples['c2']['AD'] == (0, 10, 10) and len(rec.samples['c2']['PL']) == 6
        assert rec.info['NCALLERS'] == (3, 1)
        assert rec.info['AC'] == (2, 1) and rec.info['AN'] == 6
