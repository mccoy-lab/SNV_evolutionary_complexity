// LIST_CHROMS module

nextflow.enable.dsl = 2

//

process LIST_CHROMS {

    // Contigs with records, in VCF order: the scatter of the per-chromosome steps
    tag "${meta.donor}"
    label 'pgermlinepoly'

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("${meta.donor}.pgermlinepoly_chroms.txt"), emit: chroms

    script:
    """
    # contig, length, records -> contigs with records
    bcftools index -s ${vcf} | awk '\$3 > 0 {print \$1}' > ${meta.donor}.pgermlinepoly_chroms.txt
    """

    stub:
    """
    printf 'chr1\\nchr2\\n' > ${meta.donor}.pgermlinepoly_chroms.txt
    """

}


//
