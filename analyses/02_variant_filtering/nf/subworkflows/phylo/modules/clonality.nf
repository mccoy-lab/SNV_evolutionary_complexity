// CLONALITY module

nextflow.enable.dsl = 2

include { paramsJson } from "../../common/utils.nf"

//

process CLONALITY {

    // Sequoia's binomial mixture model (--mixmodel), per clone
    tag "${meta.donor}"
    label 'plot'
    publishDir "${params.output_folder}/${meta.donor}/clonality", mode: 'copy'

    input:
    tuple val(meta), path(counts), path(samples)

    output:
    tuple val(meta), path("${meta.donor}.clonality.tsv"),         emit: table
    tuple val(meta), path("${meta.donor}.clonal_samples.txt"),    emit: clonal
    tuple val(meta), path("${meta.donor}.clonality.pdf"),         emit: pdf

    script:
    def donor = meta.donor
    """
    Rscript ${projectDir}/bin/phylo/clonality.R ${counts} ${samples} '${paramsJson('clonality_')}' \\
        ${donor}.clonality.tsv ${donor}.clonal_samples.txt ${donor}.clonality.pdf
    if [ ! -s ${donor}.clonal_samples.txt ]; then echo "no clonal clones left" >&2; exit 1; fi
    """

    stub:
    """
    touch ${meta.donor}.clonality.tsv ${meta.donor}.clonality.pdf
    printf 'cloneA\\ncloneB\\n' > ${meta.donor}.clonal_samples.txt
    """

}


//
