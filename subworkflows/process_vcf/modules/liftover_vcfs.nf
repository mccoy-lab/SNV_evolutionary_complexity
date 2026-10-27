// LIFTOVER_VCFS module

nextflow.enable.dsl = 2

//

process LIFTOVER_VCFS {

    tag "${interval_name}"
    label 'liftover'
    publishDir "${params.output_folder}/${params.individual}/liftover", mode: 'copy'

    input:
    tuple val(interval_name), path(vcf), path(vcf_tbi)

    output:
    tuple val(interval_name),
        path("${interval_name}.reject.vcf.gz"),
        path("${interval_name}.grch38.vcf.gz"),
        path("${interval_name}.grch38.vcf.gz.tbi"), emit: lifted_vcf

    script:
    // Forced output (forcecall, genotyper=gatk) also emits sites where no alt survived genotyping:
    // GATK then writes MLEAC/MLEAF (Number=A) with one value for zero ALT alleles, which +liftover rejects.
    def drop_tags = params.genotyper == 'gatk' ? "--drop-tags INFO/MLEAC,INFO/MLEAF" : ""
    """
    bcftools +liftover --no-version -Ou ${vcf} -- \\
        -s ${params.grch37} \\
        -f ${params.grch38} \\
        -c ${params.chain} \\
        --reject ${interval_name}.reject.vcf.gz \\
        --reject-type z \\
        ${drop_tags} \\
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
