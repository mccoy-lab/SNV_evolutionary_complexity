// ASCAT_ALLELE_COUNTS module

nextflow.enable.dsl = 2

//

process ASCAT_ALLELE_COUNTS {

    // alleleCounter at the masked loci, one file per chromosome, named as ascat.prepareHTS expects
    tag "${meta.donor}: ${sample}"
    label 'ascat'

    input:
    tuple val(meta), val(sample), path(bam), path(bai)
    path(loci)

    output:
    tuple val(meta), val(sample), path("${sample}_alleleFrequencies_chr*.txt"), emit: counts

    script:
    """
    # one alleleCounter per chromosome
    printf '%s\\n' {1..22} X | xargs -P ${task.cpus} -I CHR \\
        alleleCounter -l G1000_loci_hg38_chrCHR.txt -b ${bam} -o ${sample}_alleleFrequencies_chrCHR.txt \\
            -m ${params.ascat_min_base_qual} -q ${params.ascat_min_map_qual} --dense-snps
    """

    stub:
    """
    for c in {1..22} X; do printf 'CHR\\tPos\\tA\\tC\\tG\\tT\\tGood_depth\\n' > ${sample}_alleleFrequencies_chr\$c.txt; done
    """

}


//
