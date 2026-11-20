// VQSR_APPLY module

nextflow.enable.dsl = 2

//

process VQSR_APPLY {

    // SNP model first, then INDEL model on its output (INDEL mode also covers MIXED records)
    tag "${meta.donor}"
    label 'gatk'

    input:
    tuple val(meta), path(vcf), path(tbi),
        path(snp_recal), path(snp_idx), path(snp_tranches),
        path(indel_recal), path(indel_idx), path(indel_tranches)

    output:
    tuple val(meta), path("${meta.donor}.grch38.vqsr.vcf.gz"), path("${meta.donor}.grch38.vqsr.vcf.gz.tbi"), emit: vcf

    script:
    def xmx = (task.memory.toMega() * 0.85).intValue()
    """
    # SNP records
    gatk ApplyVQSR \\
        --java-options "-Xmx${xmx}m" \\
        -V ${vcf} \\
        -mode SNP \\
        --recal-file ${snp_recal} \\
        --tranches-file ${snp_tranches} \\
        --truth-sensitivity-filter-level ${params.vqsr_snp_filter_level} \\
        -O ${meta.donor}.grch38.snp_vqsr.vcf.gz

    # INDEL (and MIXED) records
    gatk ApplyVQSR \\
        --java-options "-Xmx${xmx}m" \\
        -V ${meta.donor}.grch38.snp_vqsr.vcf.gz \\
        -mode INDEL \\
        --recal-file ${indel_recal} \\
        --tranches-file ${indel_tranches} \\
        --truth-sensitivity-filter-level ${params.vqsr_indel_filter_level} \\
        -O ${meta.donor}.grch38.vqsr.vcf.gz
    """

    stub:
    """
    touch ${meta.donor}.grch38.vqsr.vcf.gz ${meta.donor}.grch38.vqsr.vcf.gz.tbi
    """

}


//
