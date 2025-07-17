#!/usr/bin/env bash

# Load input
THREADS=$1
IN_VCF=$2
REF_VCF=$3
REF_NAME=$4

# Pull loci from matched normal that are present in the filtered somatic vcf.
# Then isolate the matched normal sample from the merged vcf.
bcftools merge \
	--threads ${THREADS} \
	-R ${IN_VCF} \
	${REF_VCF} \
	${IN_VCF} |\
bcftools view \
	--samples ${REF_NAME} |\
bcftools +setGT -- -t a -n M |\
bcftools view \
	-O z \
	-o ${REF_NAME}.syntheticReference.vcf.gz
bcftools index \
	--tbi \
	${REF_NAME}.syntheticReference.vcf.gz

# For each site in the matched normal somatic sites vcf,
# create a tsv that contains the CHROM, POS, and PL scores, where the PL scores
# are set to 0,99,99.
# TODO: Change this so that only sites without PL scores are updated.
bcftools query \
	-s ${REF_NAME} \
	-f "[%CHROM\t%POS\t0,99,99\n]" \
	${REF_NAME}.syntheticReference.vcf.gz |\
bgzip -c > ${REF_NAME}.loci.tsv.gz
tabix -s1 -b2 -e2 ${REF_NAME}.loci.tsv.gz

# Annotate PL field using values generated above (assume high confidence)
bcftools annotate \
	-s ${REF_NAME} \
	-a ${REF_NAME}.loci.tsv.gz \
	-c CHROM,POS,FORMAT/PL \
	${REF_NAME}.syntheticReference.vcf.gz |\
bcftools view \
	-O z \
	-o ${REF_NAME}.syntheticReference.PL_added.vcf.gz
bcftools index \
	--tbi ${REF_NAME}.syntheticReference.PL_added.vcf.gz

# Merge reference into somatic vcf for cellphy
bcftools merge \
	${IN_VCF} \
	${REF_NAME}.syntheticReference.PL_added.vcf.gz \
	-O z \
	-o ${REF_NAME}.phylogenetic_sites.synthetic_reference.vcf.gz
bcftools index \
	--tbi ${REF_NAME}.phylogenetic_sites.synthetic_reference.vcf.gz

# Clean up
rm ${REF_NAME}.syntheticReference.vcf.gz \
	${REF_NAME}.syntheticReference.vcf.gz.tbi \
	${REF_NAME}.loci.tsv.gz \
	${REF_NAME}.loci.tsv.gz.tbi \
	${REF_NAME}.syntheticReference.PL_added.vcf.gz \
	${REF_NAME}.syntheticReference.PL_added.vcf.gz.tbi
