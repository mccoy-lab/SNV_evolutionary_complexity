#!/usr/bin/env bash
# Extract a CaVEMan flagged VCF into a TSV (NORMAL then TUMOUR per-base counts).
# Usage: extract_caveman.sh <flag.vcf.gz> <out.tsv>
set -euo pipefail

vcf=$1
out=$2

mkdir -p "$(dirname "$out")"

fmt='GT FAZ FCZ FGZ FTZ RAZ RCZ RGZ RTZ PM'

{
    printf 'CHROM\tPOS\tREF\tALT\tFILTER\tDP\tMP\tGP\tTG\tTP\tASRD\tCLPM\tASMD\tSNP'
    for s in N T; do
        for f in $fmt; do printf '\t%s_%s' "$s" "$f"; done
    done
    printf '\n'
    bcftools query \
        -f '%CHROM\t%POS\t%REF\t%ALT\t%FILTER\t%INFO/DP\t%INFO/MP\t%INFO/GP\t%INFO/TG\t%INFO/TP\t%INFO/ASRD\t%INFO/CLPM\t%INFO/ASMD\t%INFO/SNP[\t%GT\t%FAZ\t%FCZ\t%FGZ\t%FTZ\t%RAZ\t%RCZ\t%RGZ\t%RTZ\t%PM]\n' \
        "$vcf"
} > "$out"

echo "wrote $(($(wc -l < "$out") - 1)) records to $out" >&2
