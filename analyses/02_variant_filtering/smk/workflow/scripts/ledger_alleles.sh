#!/usr/bin/env bash
# Filter ledger rows counting ALT alleles by type (snp, indel, mnp, other) in a VCF.
# Multiallelic records are split first (bcftools norm -m -any, no reference), so the unit is one ALT allele at a site;
# any further arguments are bcftools view options applied after the split (e.g. -i 'INFO/AC=0').
#
# usage: ledger_alleles.sh <vcf> <donor> <step_order> <step> <status> <reason> [bcftools view options...]
# output (stdout, no header): donor, step_order, step, level, status, reason, type, sample, n
set -euo pipefail
vcf=$1 donor=$2 order=$3 step=$4 status=$5 reason=$6
shift 6

bcftools norm -m -any -Ou "$vcf" 2> /dev/null \
    | bcftools view -Ou "$@" \
    | bcftools query -f '%TYPE\n' \
    | awk -v OFS='\t' -v d="$donor" -v o="$order" -v s="$step" -v st="$status" -v r="$reason" '
        { n[tolower($1)]++ }
        END { for (t in n) print d, o, s, "allele", st, r, t, ".", n[t] }'
