// GENOTYPE_GVCFS module

nextflow.enable.dsl = 2

//

process GENOTYPE_GVCFS {

    tag "${interval_name}"
    label 'gatk'

    input:
    tuple val(interval_name), path(genomic_db)
    tuple path(ref), path(ref_fai), path(ref_dict)

    output:
    tuple val(interval_name),
        path("${interval_name}.vcf.gz"),
        path("${interval_name}.vcf.gz.tbi"), emit: multisample_vcf

    script:
    """
    gatk GenotypeGVCFs \\
        --java-options "-Xmx${(task.memory.toGiga() * 0.85).intValue()}g" \\
        -R ${ref} \\
        -V gendb://${genomic_db} \\
        -O ${interval_name}.vcf.gz
    """

    stub:
    """
    touch ${interval_name}.vcf.gz
    touch ${interval_name}.vcf.gz.tbi
    """

}


//
