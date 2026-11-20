// FILTER_GIVEN module (split VCF of the gatk engine -> only the alleles of the existing calls)

nextflow.enable.dsl = 2

//

process FILTER_GIVEN {

    label 'gatk'
    publishDir "${params.output_folder}/${params.individual}", mode: 'copy'

    input:
    tuple path(vcf), path(vcf_index)   // ${individual}.grch38.split.vcf.gz

    output:
    tuple path("${params.individual}.grch38.split.given.vcf.gz"),
          path("${params.individual}.grch38.split.given.vcf.gz.tbi"), emit: given_vcf

    script:
    """
    # INFO/GIVEN (Number=A) was set before the split: 1 for an allele of the existing calls, 0 for an
    # allele that only GATK reported at a given position
    bcftools view -i 'INFO/GIVEN=1' -Oz -o ${params.individual}.grch38.split.given.vcf.gz ${vcf}
    bcftools index -t ${params.individual}.grch38.split.given.vcf.gz

    echo "records: \$(bcftools view -H ${vcf} | wc -l); given alleles: \$(bcftools view -H ${params.individual}.grch38.split.given.vcf.gz | wc -l)" >&2
    """

    stub:
    """
    touch ${params.individual}.grch38.split.given.vcf.gz
    touch ${params.individual}.grch38.split.given.vcf.gz.tbi
    """

}


//
