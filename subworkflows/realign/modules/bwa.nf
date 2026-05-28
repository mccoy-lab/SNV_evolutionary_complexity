// BWA module — re-align interleaved FASTQ to reference, then fixmate, sort, calmd.
// All stages streamed via pipes to avoid intermediate files. -C carries the per-read
// RG:Z: tag (set by samtools fastq -T RG) into the output BAM; -H injects the original
// @RG header lines so the multi-RG provenance is preserved with a single bwa pass.
// Flags -T 30 -Y -p mirror the Sanger canpipe invocation.

nextflow.enable.dsl = 2

//

process BWA {

    tag "${clone}"
    label 'bwa'

    input:
    tuple val(clone), path(fq), path(rg_header)
    tuple path(ref), path(fai), path(amb), path(ann), path(bwt), path(pac), path(sa)

    output:
    tuple val(clone), path("${clone}.sorted.bam"), emit: bam

    script:
    """
    bwa mem \\
        -t ${task.cpus} \\
        -T 30 -Y -p -C \\
        -H ${rg_header} \\
        ${ref} ${fq} \\
      | samtools fixmate -m -u -@ ${task.cpus} - - \\
      | samtools sort -u -@ ${task.cpus} -T sort_tmp - \\
      | samtools calmd -b -@ ${task.cpus} - ${ref} \\
      > ${clone}.sorted.bam
    """

    stub:
    """
    touch ${clone}.sorted.bam
    """

}


//
