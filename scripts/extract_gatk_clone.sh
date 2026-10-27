#!/usr/bin/env bash
# Extract one clone from a multisample GATK split VCF into a TSV.
# Keeps records where the clone has coverage (DP>0) or a non-ref genotype.
# Usage: extract_gatk_clone.sh <vcf.gz> <clone> <out.tsv>
set -euo pipefail

vcf=$1
clone=$2
out=$3

mkdir -p "$(dirname "$out")"

{
    printf 'CHROM\tPOS\tSRC_CHROM\tSRC_POS\tSRC_REF_ALT\tREF\tALT\tGT\tAD\tDP\tGQ\tPL\tMIN_DP\tSB\n'
    bcftools query -s "$clone" \
        -i 'FMT/DP>0 || GT="alt"' \
        -f '%CHROM\t%POS\t%INFO/SRC_CHROM\t%INFO/SRC_POS\t%INFO/SRC_REF_ALT\t%REF\t%ALT[\t%GT\t%AD\t%DP\t%GQ\t%PL\t%MIN_DP\t%SB]\n' \
        "$vcf"
} > "$out"

echo "wrote $(($(wc -l < "$out") - 1)) records to $out" >&2
