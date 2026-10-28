// MARKDUPLICATES module — samtools markdup (matches Sanger canpipe).
// Final BAM is published to ${params.output_folder}/realigned with the
// input clone prefix (e.g. PD40315ac.v1.sample.dupmarked.bam -> PD40315ac.bam).

nextflow.enable.dsl = 2

//

process MARKDUPLICATES {

    tag "${clone}"
    label 'gatk'

    publishDir "${params.output_folder}/realigned", mode: 'copy'

    input:
    tuple val(clone), path(sorted_bam)

    output:
    tuple val(clone),
          path("${clone}.bam"),
          path("${clone}.bam.bai"), emit: bam

    script:
    """
    samtools markdup \\
        --mode s -S --include-fails \\
        -@ ${task.cpus} \\
        ${sorted_bam} ${clone}.bam

    samtools index -@ ${task.cpus} ${clone}.bam
    """

    stub:
    """
    touch ${clone}.bam ${clone}.bam.bai
    """

}


//
