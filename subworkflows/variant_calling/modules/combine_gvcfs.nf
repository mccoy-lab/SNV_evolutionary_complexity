// COMBINE_GVCFS module

nextflow.enable.dsl = 2

//

process COMBINE_GVCFS {

    tag "${batch_id}: ${interval_name}"
    label 'gatk'

    input:
    tuple val(batch_id), val(interval_name), path(vcf_files), path(tbi_files), path(interval_file)
    tuple path(ref), path(ref_fai), path(ref_dict)

    output:
    tuple val(batch_id),
        val(interval_name),
        path("${batch_id}.${interval_name}.g.vcf.gz"),
        path("${batch_id}.${interval_name}.g.vcf.gz.tbi"), emit: combined_gvcf

    script:
    def v_args = vcf_files.collect { "-V ${it}" }.join(' ')
    """
    gatk CombineGVCFs \\
        --java-options "-Xmx${(task.memory.toGiga() * 0.85).intValue()}g" \\
        -R ${ref} \\
        -L ${interval_file} \\
        ${v_args} \\
        -O ${batch_id}.${interval_name}.g.vcf.gz
    """

    stub:
    """
    touch ${batch_id}.${interval_name}.g.vcf.gz
    touch ${batch_id}.${interval_name}.g.vcf.gz.tbi
    """

}


//
