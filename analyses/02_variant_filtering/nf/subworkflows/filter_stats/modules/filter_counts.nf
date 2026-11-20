// FILTER_COUNTS module

nextflow.enable.dsl = 2

//

process FILTER_COUNTS {

    // What each filtering step does to the VCF: the per-step ledgers of a donor in one table, and the fate of each sample
    tag "${meta.donor}"
    label 'coverage'
    publishDir "${params.output_folder}/${meta.donor}/filter_stats", mode: 'copy'

    input:
    tuple val(meta), path(tables)

    output:
    tuple val(meta), path("${meta.donor}.filter_counts.tsv"), emit: ledger
    tuple val(meta), path("${meta.donor}.sample_fates.tsv"),  emit: fates

    script:
    """
    python ${projectDir}/bin/filter_stats/filter_ledger.py --tables ${tables} \\
        --ledger ${meta.donor}.filter_counts.tsv --fates ${meta.donor}.sample_fates.tsv --log filter_counts.log
    cat filter_counts.log >&2
    """

    stub:
    """
    touch ${meta.donor}.filter_counts.tsv ${meta.donor}.sample_fates.tsv
    """

}


//
