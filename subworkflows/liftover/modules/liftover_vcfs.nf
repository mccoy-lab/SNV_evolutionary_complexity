// LIFTOVER_VCFS module

nextflow.enable.dsl = 2

//

process LIFTOVER_VCFS {

    tag "${interval_name}"
    label 'liftover'
    publishDir "${params.output_folder}/${params.individual}/liftover", mode: 'copy'

    input:
    tuple val(interval_name), path(vcf), path(vcf_tbi)
    tuple path(grch37), path(grch38), path(chain)

    output:
    tuple val(interval_name),
        path("${interval_name}.reject.vcf.gz"),
        path("${interval_name}.grch38.vcf.gz"),
        path("${interval_name}.grch38.vcf.gz.tbi"), emit: lifted_vcf

    script:
    """
    bcftools +liftover --no-version -Ou ${vcf} -- \\
        -s ${grch37} \\
        -f ${grch38} \\
        -c ${chain} \\
        --reject ${interval_name}.reject.vcf.gz \\
        --reject-type z \\
        --write-src | \\
    bcftools sort -O z -o ${interval_name}.grch38.vcf.gz
    bcftools index --tbi ${interval_name}.grch38.vcf.gz
    """

    stub:
    """
    touch ${interval_name}.reject.vcf.gz
    touch ${interval_name}.grch38.vcf.gz
    touch ${interval_name}.grch38.vcf.gz.tbi
    """

}


//
