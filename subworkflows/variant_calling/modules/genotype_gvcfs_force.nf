// GENOTYPE_GVCFS_FORCE module (force-call pass at union sites)

nextflow.enable.dsl = 2

//

process GENOTYPE_GVCFS_FORCE {

    tag "${batch_id}: ${interval_name}"
    label 'gatk'

    input:
    tuple val(batch_id), val(interval_name),
        path(combined_gvcf), path(combined_gvcf_tbi),
        path(sites_vcf), path(sites_tbi),
        path(interval_file)
    tuple path(ref), path(ref_fai), path(ref_dict)

    output:
    tuple val(batch_id),
        val(interval_name),
        path("${batch_id}.${interval_name}.force.vcf.gz"),
        path("${batch_id}.${interval_name}.force.vcf.gz.tbi"), emit: vcf

    script:
    """
    gatk GenotypeGVCFs \\
        --java-options "-Xmx${(task.memory.toGiga() * 0.85).intValue()}g" \\
        -R ${ref} \\
        -V ${combined_gvcf} \\
        --alleles ${sites_vcf} \\
        -L ${sites_vcf} \\
        --force-output-intervals ${sites_vcf} \\
        --only-output-calls-starting-in-intervals \\
        -O ${batch_id}.${interval_name}.force.vcf.gz
    """

    stub:
    """
    touch ${batch_id}.${interval_name}.force.vcf.gz
    touch ${batch_id}.${interval_name}.force.vcf.gz.tbi
    """

}


//
