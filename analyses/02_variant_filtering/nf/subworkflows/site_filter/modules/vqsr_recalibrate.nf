// VQSR_RECALIBRATE module

nextflow.enable.dsl = 2

include { vqsrResourceArgs } from "../../common/utils.nf"

//

process VQSR_RECALIBRATE {

    // Site-level recalibration on the joint (multiallelic) VCF, one model per donor and mode
    tag "${meta.donor}: ${mode}"
    label 'gatk'
    publishDir "${params.output_folder}/${meta.donor}/vqsr", mode: 'copy', pattern: "*.tranches"

    input:
    tuple val(meta), val(mode), path(vcf), path(tbi)
    path(bundle)   // VQSR resource files and indexes, staged by name

    output:
    tuple val(meta), val(mode), path("${meta.donor}.${mode}.recal"), path("${meta.donor}.${mode}.recal.idx"), path("${meta.donor}.${mode}.tranches"), emit: recal

    script:
    def annotations   = params["vqsr_${mode}_annotations"].collect { "-an ${it}" }.join(' ')
    def tranches      = params.vqsr_tranches.collect { "-tranche ${it}" }.join(' ')
    def max_gaussians = params["vqsr_${mode}_max_gaussians"]
    def resources     = vqsrResourceArgs(mode)
    def xmx           = (task.memory.toMega() * 0.85).intValue()
    """
    gatk VariantRecalibrator \\
        --java-options "-Xmx${xmx}m" \\
        -V ${vcf} \\
        -mode ${mode.toUpperCase()} \\
        ${annotations} \\
        ${tranches} \\
        --max-gaussians ${max_gaussians} \\
        ${resources} \\
        -O ${meta.donor}.${mode}.recal \\
        --tranches-file ${meta.donor}.${mode}.tranches
    """

    stub:
    """
    touch ${meta.donor}.${mode}.recal ${meta.donor}.${mode}.recal.idx ${meta.donor}.${mode}.tranches
    """

}


//
