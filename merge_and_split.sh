#!/usr/bin/env bash
set -euo pipefail

THREADS=8
SAMPLE=PD44579

bcftools merge -m all \
    --threads "$THREADS" \
    -Oz -o ${SAMPLE}.merged.vcf.gz \
    ${SAMPLE}_a.grch38.split.vcf.gz \
    ${SAMPLE}_b.grch38.split.vcf.gz
bcftools index --tbi --threads "$THREADS" ${SAMPLE}.merged.vcf.gz

bcftools norm -m -any \
    --threads "$THREADS" \
    -Oz -o ${SAMPLE}.grch38.split.vcf.gz \
    ${SAMPLE}.merged.vcf.gz
bcftools index --tbi --threads "$THREADS" ${SAMPLE}.grch38.split.vcf.gz
