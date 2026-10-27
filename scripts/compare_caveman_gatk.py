#!/usr/bin/env python
"""
Compare GATK calls for one clone against CaVEMan calls.

Matching is done in GRCh37 space: the GATK split VCF carries the pre-liftover
coordinates (INFO/SRC_CHROM, SRC_POS, SRC_REF_ALT), so CaVEMan is not lifted.
Only SNVs are compared (the CaVEMan flag VCF is SNV-only).

Inputs are the TSVs written by extract_gatk_clone.sh and extract_caveman.sh.
"""

import argparse
import os

import numpy as np
import pandas as pd

BASES = 'ACGT'
BASE_IDX = {b: i for i, b in enumerate(BASES)}
COMP = {'A': 'T', 'C': 'G', 'G': 'C', 'T': 'A'}


def load_caveman(path):
    df = pd.read_csv(path, sep='\t', dtype={'CHROM': str}, na_values=['.'])
    for prefix in ('N', 'T'):
        counts = np.column_stack([
            df[f'{prefix}_F{b}Z'].to_numpy() + df[f'{prefix}_R{b}Z'].to_numpy() for b in BASES
        ])
        rows = np.arange(len(df))
        df[f'{prefix}_AD_ref'] = counts[rows, df['REF'].map(BASE_IDX).to_numpy()]
        df[f'{prefix}_AD_alt'] = counts[rows, df['ALT'].map(BASE_IDX).to_numpy()]
        df[f'{prefix}_DP'] = counts.sum(axis=1)
    df['T_VAF'] = df['T_AD_alt'] / df['T_DP'].replace(0, np.nan)
    df['cav_set'] = np.where(
        df['FILTER'] == 'PASS', 'PASS',
        np.where(df['FILTER'] == 'VUM', 'VUM_only', 'other_flagged')
    )
    return df


def atomize_substitutions(df):
    """
    Split equal-length substitutions (padded SNVs such as CT>AT, and MNVs) into one
    SNV row per differing base. Strand-flipped or unmapped records are skipped. The
    genotype and AD of the parent record are copied, so they describe the whole
    allele, not the single base: such rows carry atomized=True.
    """
    equal = (
        df['REF'].str.len().eq(df['ALT'].str.len()) & df['REF'].str.len().gt(1)
        & ~df['ALT'].str.contains(r'[*<]', regex=True) & df['SRC_POS'].notna()
    )
    sub = df[equal]
    src_ref = sub['SRC_REF_ALT'].fillna('').str.split(',').str[0]
    sub = sub[src_ref.eq(sub['REF'])]

    rows = []
    for rec in sub.to_dict('records'):
        for i, (r, a) in enumerate(zip(rec['REF'], rec['ALT'])):
            if r != a and r in BASES and a in BASES:
                new = dict(rec)
                new.update(POS=rec['POS'] + i, SRC_POS=int(rec['SRC_POS']) + i, REF=r, ALT=a,
                           SRC_REF_ALT=f'{r},{a}', atomized=True)
                rows.append(new)
    return pd.DataFrame(rows, columns=df.columns)


def load_gatk(path):
    df = pd.read_csv(
        path, sep='\t', dtype={'CHROM': str, 'SRC_CHROM': str}, na_values=['.'], low_memory=False
    )
    n_total = len(df)
    df['atomized'] = False
    df = pd.concat([df, atomize_substitutions(df)], ignore_index=True)

    df['is_snv'] = df['REF'].str.len().eq(1) & df['ALT'].isin(list(BASES))
    df['mapped'] = df['SRC_CHROM'].notna() & df['SRC_POS'].notna()

    gt = df['GT'].fillna('.').str.replace('|', '/', regex=False)
    df['has_alt'] = gt.str.contains('1', regex=False)
    df['gt_class'] = np.select(
        [gt.eq('0/0'), gt.isin(['0/1', '1/0']), gt.eq('1/1'), df['has_alt'], gt.str.contains('.', regex=False)],
        ['hom_ref', 'het', 'hom_alt', 'other_alt', 'no_call'],
        default='other',
    )

    ad = df['AD'].fillna('').str.extract(r'^(\d+),(\d+)').astype(float)
    df['AD_ref'] = ad[0]
    df['AD_alt'] = ad[1]
    df['VAF'] = df['AD_alt'] / (df['AD_ref'] + df['AD_alt']).replace(0, np.nan)

    # Work back to the GRCh37 alleles, undoing a strand flip if liftover did one
    src_ref = df['SRC_REF_ALT'].fillna('').str.split(',').str[0]
    flipped = src_ref.map(COMP).eq(df['REF']) & src_ref.ne(df['REF'])
    df['strand_flipped'] = flipped
    df['key_ref'] = np.where(src_ref.str.len().eq(1), src_ref, df['REF'])
    df['key_alt'] = np.where(flipped, df['ALT'].map(COMP), df['ALT'])
    df['key_chrom'] = df['SRC_CHROM']
    df['key_pos'] = df['SRC_POS']
    return df, n_total


def merge_intervals(starts, ends):
    order = np.argsort(starts)
    starts, ends = starts[order], ends[order]
    out_s, out_e = [starts[0]], [ends[0]]
    for s, e in zip(starts[1:], ends[1:]):
        if s <= out_e[-1]:
            out_e[-1] = max(out_e[-1], e)
        else:
            out_s.append(s)
            out_e.append(e)
    return np.array(out_s), np.array(out_e)


def load_no_analysis(path):
    bed = pd.read_csv(path, sep='\t', header=None, names=['chrom', 'start', 'end'], dtype={'chrom': str})
    return {c: merge_intervals(g['start'].to_numpy(), g['end'].to_numpy()) for c, g in bed.groupby('chrom')}


def in_no_analysis(chroms, pos, intervals):
    """BED is 0-based half-open; pos is 1-based."""
    result = np.zeros(len(pos), dtype=bool)
    p0 = np.asarray(pos) - 1
    chroms = np.asarray(chroms)
    for c in np.unique(chroms):
        if c not in intervals:
            continue
        sel = np.where(chroms == c)[0]
        starts, ends = intervals[c]
        i = np.searchsorted(starts, p0[sel], side='right') - 1
        ok = i >= 0
        hit = np.zeros(len(sel), dtype=bool)
        hit[ok] = p0[sel][ok] < ends[i[ok]]
        result[sel] = hit
    return result


def vaf_bin(v):
    return pd.cut(v, [0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.6, 0.9, 1.0], include_lowest=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--gatk', required=True)
    ap.add_argument('--caveman', required=True)
    ap.add_argument('--no-analysis', required=True)
    ap.add_argument('--outdir', required=True)
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    cav = load_caveman(args.caveman)
    gatk, n_gatk_total = load_gatk(args.gatk)
    intervals = load_no_analysis(args.no_analysis)

    summary = []

    def add(section, metric, value):
        summary.append({'section': section, 'metric': metric, 'value': value})

    # --- basic counts
    snv = gatk[gatk['is_snv']]
    add('gatk', 'records_with_coverage_or_alt', n_gatk_total)
    add('gatk', 'snv_records', len(snv))
    add('gatk', 'non_snv_records', n_gatk_total - len(snv))
    add('gatk', 'snv_unmapped_no_SRC', int((~snv['mapped']).sum()))
    add('gatk', 'snv_strand_flipped', int(snv['strand_flipped'].sum()))
    add('gatk', 'snv_alt_called', int(snv['has_alt'].sum()))
    for k, v in snv['gt_class'].value_counts().items():
        add('gatk_gt_class', k, int(v))
    for k, v in cav['cav_set'].value_counts().items():
        add('caveman_sets', k, int(v))

    # --- one GATK record per key (keep the deepest if duplicated)
    keyed = snv[snv['mapped']].copy()
    keyed['key_pos'] = keyed['key_pos'].astype(int)
    keycols = ['key_chrom', 'key_pos', 'key_ref', 'key_alt']
    n_dup = int(keyed.duplicated(keycols).sum())
    add('gatk', 'duplicate_keys_dropped', n_dup)
    keyed = keyed.sort_values(['atomized', 'DP'], ascending=[True, False]).drop_duplicates(keycols)

    g = keyed[keycols + ['GT', 'gt_class', 'has_alt', 'AD_ref', 'AD_alt', 'DP', 'VAF', 'GQ', 'PL', 'atomized']].rename(
        columns={'key_chrom': 'CHROM', 'key_pos': 'POS', 'key_ref': 'REF', 'key_alt': 'ALT',
                 'GT': 'g_GT', 'gt_class': 'g_class', 'has_alt': 'g_has_alt', 'AD_ref': 'g_AD_ref',
                 'AD_alt': 'g_AD_alt', 'DP': 'g_DP', 'VAF': 'g_VAF', 'GQ': 'g_GQ', 'PL': 'g_PL',
                 'atomized': 'g_atomized'}
    )

    cav_cols = ['CHROM', 'POS', 'REF', 'ALT', 'FILTER', 'cav_set', 'DP', 'MP', 'TP', 'T_AD_ref',
                'T_AD_alt', 'T_DP', 'T_VAF', 'N_AD_alt', 'N_DP']
    merged = cav[cav_cols].rename(columns={'DP': 'cav_INFO_DP'}).merge(
        g, on=['CHROM', 'POS', 'REF', 'ALT'], how='left'
    )
    merged['in_gatk'] = merged['g_DP'].notna() | merged['g_class'].notna()

    # --- CaVEMan sites seen from GATK
    for s, grp in merged.groupby('cav_set'):
        add(f'cav_in_gatk[{s}]', 'n', len(grp))
        add(f'cav_in_gatk[{s}]', 'record_in_gatk', int(grp['in_gatk'].sum()))
        for k, v in grp['g_class'].fillna('absent').value_counts().items():
            add(f'cav_in_gatk[{s}]', f'gt_{k}', int(v))
        add(f'cav_in_gatk[{s}]', 'median_cav_T_DP', float(grp['T_DP'].median()))
        add(f'cav_in_gatk[{s}]', 'median_gatk_DP_where_present', float(grp['g_DP'].median()))

    # --- AD / DP / VAF at shared sites (both have data)
    add('gatk', 'snv_rows_from_atomized_substitutions', int(snv['atomized'].sum()))
    add('shared_metrics', 'sites_excluded_atomized', int(merged['g_atomized'].fillna(False).sum()))
    both = merged[merged['g_DP'].notna() & (merged['T_DP'] > 0) & ~merged['g_atomized'].fillna(False).astype(bool)]
    for s, grp in list(both.groupby('cav_set')) + [('all', both)]:
        if len(grp) < 3:
            continue
        d_alt = grp['g_AD_alt'] - grp['T_AD_alt']
        add(f'shared_metrics[{s}]', 'n', len(grp))
        add(f'shared_metrics[{s}]', 'pearson_VAF', float(grp['g_VAF'].corr(grp['T_VAF'])))
        add(f'shared_metrics[{s}]', 'spearman_VAF', float(grp['g_VAF'].corr(grp['T_VAF'], method='spearman')))
        add(f'shared_metrics[{s}]', 'pearson_DP', float(grp['g_DP'].corr(grp['T_DP'])))
        add(f'shared_metrics[{s}]', 'median_DP_ratio_gatk_over_cav', float((grp['g_DP'] / grp['T_DP']).median()))
        add(f'shared_metrics[{s}]', 'median_AD_alt_diff_gatk_minus_cav', float(d_alt.median()))
        add(f'shared_metrics[{s}]', 'frac_AD_alt_equal', float((d_alt == 0).mean()))
        add(f'shared_metrics[{s}]', 'frac_AD_alt_within_1', float((d_alt.abs() <= 1).mean()))

    # --- GATK-only alt calls (SNV, mapped, alt called, no CaVEMan record at all)
    cav_keys = set(zip(cav['CHROM'], cav['POS'], cav['REF'], cav['ALT']))
    alt = keyed[keyed['has_alt']].copy()
    alt['in_cav'] = [k in cav_keys for k in zip(alt['key_chrom'], alt['key_pos'], alt['key_ref'], alt['key_alt'])]
    only = alt[~alt['in_cav']].copy()
    only['in_no_analysis'] = in_no_analysis(only['key_chrom'], only['key_pos'], intervals)
    add('gatk_only', 'alt_called_snvs_total', len(alt))
    add('gatk_only', 'not_in_caveman', len(only))
    add('gatk_only', 'frac_in_no_analysis', float(only['in_no_analysis'].mean()))
    add('gatk_only', 'median_DP', float(only['DP'].median()))
    add('gatk_only', 'median_AD_alt', float(only['AD_alt'].median()))
    for k, v in only['gt_class'].value_counts().items():
        add('gatk_only_gt_class', k, int(v))
    for lo, hi, lab in [(1, 1, '1'), (2, 2, '2'), (3, 5, '3-5'), (6, 10, '6-10'), (11, 10**9, '>10')]:
        n = int(((only['AD_alt'] >= lo) & (only['AD_alt'] <= hi)).sum())
        add('gatk_only_AD_alt', lab, n)
    vb = vaf_bin(only['VAF']).value_counts().sort_index()
    for k, v in vb.items():
        add('gatk_only_VAF', str(k), int(v))

    # share of CaVEMan sites inside no-analysis (should be ~0)
    cav_na = in_no_analysis(cav['CHROM'], cav['POS'], intervals)
    add('caveman', 'frac_sites_in_no_analysis', float(cav_na.mean()))

    pd.DataFrame(summary).to_csv(os.path.join(args.outdir, 'summary.tsv'), sep='\t', index=False)
    for name, df in [('merged_caveman_sites', merged), ('gatk_only_alt_snvs', only)]:
        try:
            df.to_parquet(os.path.join(args.outdir, f'{name}.parquet'), index=False)
        except ImportError:
            df.to_csv(os.path.join(args.outdir, f'{name}.tsv.gz'), sep='\t', index=False)

    print(pd.DataFrame(summary).to_string(index=False))


if __name__ == '__main__':
    main()
