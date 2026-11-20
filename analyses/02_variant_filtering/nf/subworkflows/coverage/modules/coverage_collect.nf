// COVERAGE_COLLECT module

nextflow.enable.dsl = 2

include { paramsJson } from "../../common/utils.nf"

//

process COVERAGE_COLLECT {

    // Per-clone coverage table; ASCAT runs only on clones that pass this filter
    tag "${meta.donor}"
    label 'coverage'
    publishDir "${params.output_folder}/${meta.donor}/coverage", mode: 'copy'

    input:
    tuple val(meta), path(clones), path(dist), path(summary)
    path(accessible)

    output:
    tuple val(meta), path("${meta.donor}.library_coverage.tsv"), emit: table
    tuple val(meta), path("${meta.donor}.coverage_drop.txt"),    emit: drop
    tuple val(meta), path("${meta.donor}.coverage_pass.txt"),    emit: passed

    script:
    def donor    = meta.donor
    def settings = paramsJson('coverage_')
    """
    python ${projectDir}/bin/coverage/coverage_filter.py \\
        --donor ${donor} \\
        --accessible ${accessible} \\
        --clones ${clones} \\
        --dist ${dist} \\
        --summary ${summary} \\
        --params '${settings}' \\
        --table ${donor}.library_coverage.tsv \\
        --drop ${donor}.coverage_drop.txt \\
        --passed ${donor}.coverage_pass.txt
    """

    stub:
    """
    cp ${clones} ${meta.donor}.coverage_pass.txt
    : > ${meta.donor}.coverage_drop.txt
    printf 'sample\\tpass\\n' > ${meta.donor}.library_coverage.tsv
    """

}


//
