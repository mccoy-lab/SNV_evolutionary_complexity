// READ_FILTER_PLOT module

nextflow.enable.dsl = 2

//

process READ_FILTER_PLOT {

    // One panel per read-level flag: distribution of its metric, stacked by allele fate, with the threshold
    tag "${meta.donor}"
    label 'plot'
    publishDir "${params.output_folder}/${meta.donor}/read_filter", mode: 'copy'

    input:
    tuple val(meta), path(stats), path(settings)   // settings as applied, with the donor's min_mut_reads

    output:
    tuple val(meta), path("${meta.donor}.read_filter_plots.pdf"), emit: pdf

    script:
    """
    Rscript ${projectDir}/bin/snv_filter/plot_read_filter.R ${stats} "\$(cat ${settings})" ${meta.donor}.read_filter_plots.pdf
    """

    stub:
    """
    touch ${meta.donor}.read_filter_plots.pdf
    """

}


//
