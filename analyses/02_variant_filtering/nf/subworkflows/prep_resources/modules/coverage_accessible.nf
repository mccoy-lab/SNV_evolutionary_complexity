// COVERAGE_ACCESSIBLE module

nextflow.enable.dsl = 2

//

process COVERAGE_ACCESSIBLE {

    // Autosomal bases (chr1-chr22) outside the site mask
    label 'coverage'

    input:
    path(vcf)
    path(mask)

    output:
    path("coverage_accessible.bed"), emit: bed

    script:
    """
    # autosomes as whole-contig intervals from the VCF header, minus the site mask
    bcftools view -h ${vcf} \\
        | sed -n 's/^##contig=<ID=\\([^,>]*\\),.*length=\\([0-9]*\\).*/\\1\\t0\\t\\2/p' \\
        | awk '\$1 ~ /^chr([1-9]|1[0-9]|2[0-2])\$/' \\
        | bedtools subtract -a - -b ${mask} > coverage_accessible.bed
    """

    stub:
    """
    touch coverage_accessible.bed
    """

}


//
