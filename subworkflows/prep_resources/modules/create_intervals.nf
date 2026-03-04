// CREATE_INTERVALS module

nextflow.enable.dsl = 2

//

process CREATE_INTERVALS {
    
    label 'gatk'

    input:
    path(ref)
    path(fai)
    path(ref_dict)

    output:
    path("genomic_intervals/"), emit: intervals_dir

    script:
    def chrom_args = (1..22).collect { "-L ${it}" }.join(" ")
    """
    mkdir -p genomic_intervals/
    gatk SplitIntervals \\
        -R ${ref} \\
        --scatter-count ${params.scatter_count} \\
        ${chrom_args} \\
        --dont-mix-contigs \\
        -O genomic_intervals/
    """

    stub:
    """
    mkdir -p genomic_intervals/
    touch genomic_intervals/0000-scattered.interval_list
    touch genomic_intervals/0001-scattered.interval_list
    """

}


//
