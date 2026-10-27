// PILEUP_COUNTS module (force-call the sites of one interval in one clone BAM)

nextflow.enable.dsl = 2

//

process PILEUP_COUNTS {

    tag "${clone_name}:${interval_name}"
    label 'forcecall'

    input:
    tuple val(clone_name), path(bam), path(bai), val(interval_name), path(sites), path(sites_tbi)

    output:
    tuple val(interval_name), val(clone_name),
        path("${clone_name}.${interval_name}.counts.tsv.gz"), emit: counts

    script:
    def overlaps = params.ignore_overlaps ? "" : "--no-ignore-overlaps"
    """
    python ${projectDir}/bin/force_call/pileup_counts.py \\
        --bam ${bam} \\
        --sites ${sites} \\
        --out ${clone_name}.${interval_name}.counts.tsv.gz \\
        --min-mq ${params.min_mq} \\
        --min-bq ${params.min_bq} \\
        ${overlaps}
    """

    stub:
    """
    touch ${clone_name}.${interval_name}.counts.tsv.gz
    """

}


//
