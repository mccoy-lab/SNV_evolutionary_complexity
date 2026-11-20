// FILTER_COUNTS_PLOT module

nextflow.enable.dsl = 2

//

process FILTER_COUNTS_PLOT {

    // Alluvial plot of the SNV alleles through the filtering steps
    tag "${meta.donor}"
    label 'plot'
    publishDir "${params.output_folder}/${meta.donor}/filter_stats", mode: 'copy'

    input:
    tuple val(meta), path(ledger)

    output:
    tuple val(meta), path("${meta.donor}.filter_counts.pdf"), emit: pdf

    script:
    """
    Rscript ${projectDir}/bin/filter_stats/plot_filter_alluvial.R ${ledger} ${meta.donor}.filter_counts.pdf
    """

    stub:
    """
    touch ${meta.donor}.filter_counts.pdf
    """

}


//
