// BAM2FASTQ module — name-group input BAM and stream interleaved FASTQ
// preserving per-read @RG (read group) tags via samtools fastq -T RG.

nextflow.enable.dsl = 2

//

process BAM2FASTQ {

    tag "${clone}"
    label 'gatk'

    input:
    tuple val(clone), path(bam)

    output:
    tuple val(clone),
          path("${clone}.interleaved.fq.gz"),
          path("${clone}.rg.txt"), emit: fastq

    script:
    """
    samtools view -H ${bam} | grep '^@RG' > ${clone}.rg.txt

    samtools collate -Ou -@ ${task.cpus} ${bam} ${clone}.collate_tmp \\
      | samtools fastq -T RG -@ ${task.cpus} - \\
      | gzip -1 > ${clone}.interleaved.fq.gz
    """

    stub:
    """
    touch ${clone}.interleaved.fq.gz ${clone}.rg.txt
    """

}


//
