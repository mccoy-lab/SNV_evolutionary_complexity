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
    """
    # Detect chr prefix from reference dict
    if grep -qP '\\tSN:chr1\\t' ${ref_dict}; then
        prefix="chr"
    else
        prefix=""
    fi

    # MT chromosome handling
    if [ "\${prefix}" = "chr" ]; then mt="chrM"; else mt="MT"; fi
    chrom_args=\$(for c in \$(seq 1 22) X Y; do printf -- "-L \${prefix}\${c} "; done)
    chrom_args="\${chrom_args} -L \${mt}"

    # Create genomic intervals with GATK SplitIntervals
    mkdir -p genomic_intervals/
    gatk SplitIntervals \\
        -R ${ref} \\
        --scatter-count ${params.scatter_count} \\
        \$chrom_args \\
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
