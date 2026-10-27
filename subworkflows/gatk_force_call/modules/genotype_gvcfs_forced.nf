// GENOTYPE_GVCFS_FORCED module (joint genotyping that outputs every given site)

nextflow.enable.dsl = 2

//

process GENOTYPE_GVCFS_FORCED {

    tag "${batch_id}: ${interval_name}"
    label 'gatk'

    input:
    tuple val(batch_id), val(interval_name), path(combined_gvcf), path(combined_gvcf_tbi),
        path(sites_vcf), path(sites_tbi)
    tuple path(ref), path(ref_fai), path(ref_dict)

    output:
    tuple val(batch_id),
        val(interval_name),
        path("${batch_id}.${interval_name}.vcf.gz"),
        path("${batch_id}.${interval_name}.vcf.gz.tbi"), emit: multisample_vcf

    script:
    // By default GenotypeGVCFs drops a site whose QUAL is below the call-confidence threshold (30).
    // Passing the given sites as --force-output-intervals switches those sites to
    // EMIT_ALL_ACTIVE_SITES, so every given allele is output whatever its confidence.
    def force_args = params.gga_force_output ? "--force-output-intervals sites.bed" : ""
    """
    # Same pre-filter as GENOTYPE_GVCFS: drop variant records with no usable PLs
    no_pl='N_ALT>1 && N_PASS(FMT/PL[:0]!="." & (FMT/DP!=0 | FMT/GQ!=0))==0'
    bcftools view -e "\$no_pl" -Oz -o pl_filtered.g.vcf.gz ${combined_gvcf}
    bcftools index -t pl_filtered.g.vcf.gz
    echo "Dropped \$(bcftools view -H -i "\$no_pl" ${combined_gvcf} | wc -l) record(s) without usable PLs." >&2

    # Given sites as BED (0-based, half-open): POS-1 .. POS+len(REF)-1
    bcftools query -f '%CHROM\\t%POS0\\t%END\\n' ${sites_vcf} > sites.bed

    gatk GenotypeGVCFs \\
        --java-options "-Xmx${(task.memory.toGiga() * 0.85).intValue()}g" \\
        -R ${ref} \\
        -V pl_filtered.g.vcf.gz \\
        ${force_args} \\
        -O ${batch_id}.${interval_name}.vcf.gz
    """

    stub:
    """
    touch ${batch_id}.${interval_name}.vcf.gz
    touch ${batch_id}.${interval_name}.vcf.gz.tbi
    """

}


//
