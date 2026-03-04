// HAPLOTYPECALLER module

nextflow.enable.dsl = 2

//

process HAPLOTYPECALLER {

    tag "${clone_name}: ${interval_name}"
    label 'gatk'

    input:
    tuple val(clone_name), val(interval_name), path(bam), path(bai), path(interval_file)
    tuple path(ref), path(ref_fai), path(ref_dict)

    output:
    tuple val(clone_name),
        val(interval_name),
        path("${clone_name}.${interval_name}.g.vcf.gz"),
        path("${clone_name}.${interval_name}.g.vcf.gz.tbi"), emit: vcf_files

    script:
    """
    gatk HaplotypeCaller \\
        --java-options "-Xmx${(task.memory.toGiga() * 0.85).intValue()}g" \\
        --native-pair-hmm-threads ${task.cpus} \\
        --emit-ref-confidence GVCF \\
        --reference ${ref} \\
        --intervals ${interval_file} \\
        --input ${bam} \\
        --read-index ${bai} \\
        --output ${clone_name}.${interval_name}.g.vcf.gz
    """

    stub:
    """
    touch ${clone_name}.${interval_name}.g.vcf.gz
    touch ${clone_name}.${interval_name}.g.vcf.gz.tbi
    """

}


//
