// LIBRARY_COVERAGE module

nextflow.enable.dsl = 2

//

process LIBRARY_COVERAGE {

    // mosdepth over the accessible autosomal bases only. Mosdepth's default flag filter drops unmapped, secondary,
    // QC-fail and duplicate reads, and overlapping mates are counted once.
    tag "${meta.donor}: ${sample}"
    label 'coverage'
    publishDir "${params.output_folder}/${meta.donor}/coverage/${sample}", mode: 'copy'

    input:
    tuple val(meta), val(sample), path(bam), path(bai)
    path(accessible)

    output:
    tuple val(meta), val(sample), path("${sample}.mosdepth.region.dist.txt"), path("${sample}.mosdepth.summary.txt"), emit: coverage

    script:
    """
    mosdepth --threads ${task.cpus} \\
        --no-per-base \\
        --by ${accessible} \\
        --mapq ${params.coverage_min_mapq} \\
        ${sample} \\
        ${bam}
    rm -f ${sample}.regions.bed.gz ${sample}.regions.bed.gz.csi
    """

    stub:
    """
    touch ${sample}.mosdepth.region.dist.txt ${sample}.mosdepth.summary.txt
    """

}


//
