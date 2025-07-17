#!/usr/bin/env bash

#*Load inputs:
threads=$1
input_vcf=$2
sample_list=$3
output_tmp_vcf=$4
output_vcf=$5

#*Variable loading QC:
# TODO: Remove this block
echo "Threads: ${threads}"
echo "Input VCF: ${input_vcf}"
echo "Sample list: ${sample_list}"
echo "Output temporary VCF: ${output_tmp_vcf}"
echo "Output VCF: ${output_vcf}"

#* Filter out bad VAF samples
echo "Filtering out samples failing VAF LRT..."
bcftools view \
    --threads ${threads} \
    -S ${sample_list} \
    --trim-alt-alleles \
    ${input_vcf} |\
bcftools view \
    --threads ${threads} \
    --include 'AC > 0' \
    -O z \
    -o ${output_tmp_vcf}

#* Index the filtered VCF
echo "Indexing filtered VCF..."
bcftools index \
    --threads ${threads} \
    --tbi ${output_tmp_vcf}

#* Recompute INFO field for final vcf output
echo "Recomputing AC, AN, AF, and DP INFO fields..."
bcftools annotate \
    --threads ${threads} \
    -x INFO/AC,INFO/AN,INFO/AF,INFO/DP \
    ${output_tmp_vcf} |\
    bcftools +fill-tags \
        --threads ${threads} -- \
            -t AN,AC,AF |\
    bcftools +fill-tags \
        --threads ${threads} \
        -O z \
        -o ${output_vcf} -- \
            -t 'DP:1=int(sum(FORMAT/DP))'

#* Index the final vcf output
echo "Indexing final VCF..."
bcftools index --threads ${threads} --tbi ${output_vcf}