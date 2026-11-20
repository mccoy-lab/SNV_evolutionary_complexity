// SNV_FILTER_PLOT module

nextflow.enable.dsl = 2

include { paramsJson } from "../../common/utils.nf"

//

process SNV_FILTER_PLOT {

    // One panel per filter: distribution of the statistic it thresholds, stacked by site fate, with the threshold
    tag "${meta.donor}"
    label 'plot'
    publishDir "${params.output_folder}/${meta.donor}/snv_filter", mode: 'copy'

    input:
    tuple val(meta), path(stats)

    output:
    tuple val(meta), path("${meta.donor}.snv_filter_plots.pdf"), emit: pdf

    script:
    // the script parses a flat JSON of numbers, so the list-valued sensitivity settings are left out
    """
    Rscript ${projectDir}/bin/snv_filter/plot_snv_filter.R ${stats} '${paramsJson('snv_filter_', true)}' ${meta.donor}.snv_filter_plots.pdf
    """

    stub:
    """
    touch ${meta.donor}.snv_filter_plots.pdf
    """

}


//
