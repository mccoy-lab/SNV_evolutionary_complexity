// ARM_CNA module

nextflow.enable.dsl = 2

include { paramsJson } from "../../common/utils.nf"

//

process ARM_CNA {

    // Per clone and arm, the share of the arm's segmented span covered by altered ASCAT copy-number segments; arms
    // over cna_mask_min_arm_frac are called, and a chromosome is called whole when all its assessable arms are.
    tag "${meta.donor}"
    label 'coverage'
    publishDir "${params.output_folder}/${meta.donor}/cnv", mode: 'copy'

    input:
    tuple val(meta), path(regions), path(summary)
    path(arms)

    output:
    tuple val(meta), path("${meta.donor}.arm_cna.tsv"),      emit: table
    tuple val(meta), path("${meta.donor}.arm_cna_mask.bed"), emit: mask

    script:
    """
    python ${projectDir}/bin/cna_mask/arm_cna.py \\
        --donor ${meta.donor} \\
        --regions ${regions} \\
        --summary ${summary} \\
        --arms ${arms} \\
        --params '${paramsJson('cna_mask_')}' \\
        --table ${meta.donor}.arm_cna.tsv \\
        --mask ${meta.donor}.arm_cna_mask.bed
    """

    stub:
    """
    touch ${meta.donor}.arm_cna.tsv ${meta.donor}.arm_cna_mask.bed
    """

}


//
