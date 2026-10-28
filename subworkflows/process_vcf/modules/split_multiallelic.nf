// SPLIT_MULTIALLELIC module

nextflow.enable.dsl = 2

//

process SPLIT_MULTIALLELIC {

    label 'gatk'
    publishDir "${params.output_folder}/${params.individual}", mode: 'copy'

    input:
    tuple path(vcf), path(vcf_index)

    output:
    tuple path(vcf), path(vcf_index),                           emit: input_vcf
    tuple path("${params.individual}.grch38.split.vcf.gz"),
          path("${params.individual}.grch38.split.vcf.gz.tbi"), emit: final_vcf

    script:
    """
    bcftools norm -m -any \\
        --threads ${task.cpus} \\
        -O z \\
        -o ${params.individual}.grch38.split.vcf.gz \\
        ${vcf}
    bcftools index --tbi \\
        --threads ${task.cpus} \\
        ${params.individual}.grch38.split.vcf.gz
    """

    stub:
    """
    touch ${params.individual}.grch38.split.vcf.gz
    touch ${params.individual}.grch38.split.vcf.gz.tbi
    """

}


//
