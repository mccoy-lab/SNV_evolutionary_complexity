// INDEX_BAM module

nextflow.enable.dsl = 2

//

process INDEX_BAM {

    tag "${clone_name}"
    label 'gatk'

    input:
    tuple val(clone_name), path(bam)

    output:
    tuple val(clone_name), path(bam), path("${bam}.bai"), emit: indexed_bams

    script:
    """
    samtools index -@ ${task.cpus} -b ${bam} ${bam}.bai
    """

    stub:
    """
    touch ${bam}.bai
    """

}


//
