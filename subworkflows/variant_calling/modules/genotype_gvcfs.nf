// GENOTYPE_GVCFS module (discovery pass)

nextflow.enable.dsl = 2

//

process GENOTYPE_GVCFS {

    tag "${batch_id}: ${interval_name}"
    label 'gatk'

    input:
    tuple val(batch_id), val(interval_name), path(combined_gvcf), path(combined_gvcf_tbi)
    tuple path(ref), path(ref_fai), path(ref_dict)

    output:
    tuple val(batch_id),
        val(interval_name),
        path("${batch_id}.${interval_name}.vcf.gz"),
        path("${batch_id}.${interval_name}.vcf.gz.tbi"), emit: multisample_vcf

    script:
    """
    gatk GenotypeGVCFs \\
        --java-options "-Xmx${(task.memory.toGiga() * 0.85).intValue()}g" \\
        -R ${ref} \\
        -V ${combined_gvcf} \\
        -O ${batch_id}.${interval_name}.vcf.gz
    """

    stub:
    """
    touch ${batch_id}.${interval_name}.vcf.gz
    touch ${batch_id}.${interval_name}.vcf.gz.tbi
    """

}


//
