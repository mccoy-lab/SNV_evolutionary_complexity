// FILTER_SUMMARY module

nextflow.enable.dsl = 2

import groovy.json.JsonOutput

//

process FILTER_SUMMARY {

    // Filtering outcomes across every donor, grouped by the manifest's dataset; see bin/filter_stats/filter_summary.py
    tag "all donors"
    label 'sample_qc'   // numpy + matplotlib
    publishDir "${params.output_folder}/filter_summary", mode: 'copy'

    input:
    tuple val(metas), path(ledgers), path(fates), path(snv_summaries), path(read_summaries), path(read_settings), path(sample_qc)   // one file per donor, in metas order

    output:
    path("filter_steps.tsv"),           emit: steps
    path("flag_summary.tsv"),           emit: flags
    path("read_filter_thresholds.tsv"), emit: thresholds
    path("clone_fates.tsv"),            emit: clone_fates
    path("clone_qc.tsv"),               emit: clone_qc
    path("filter_summary.pdf"),         emit: pdf

    script:
    def donors = JsonOutput.toJson(metas.collect { [donor: it.donor, dataset: it.dataset] })
    """
    python ${projectDir}/bin/filter_stats/filter_summary.py --donors '${donors}' \\
        --ledger ${ledgers} --fates ${fates} \\
        --snv-summary ${snv_summaries} --read-summary ${read_summaries} \\
        --read-settings ${read_settings} --sample-qc ${sample_qc} \\
        --out-steps filter_steps.tsv --out-flags flag_summary.tsv --out-thresholds read_filter_thresholds.tsv \\
        --out-clone-fates clone_fates.tsv --out-clone-qc clone_qc.tsv --out-pdf filter_summary.pdf
    """

    stub:
    """
    touch filter_steps.tsv flag_summary.tsv read_filter_thresholds.tsv clone_fates.tsv clone_qc.tsv filter_summary.pdf
    """

}


//
