// READ_METRICS module

nextflow.enable.dsl = 2

import groovy.json.JsonOutput

//

process READ_METRICS {

    // Scatter: read metrics of the PASS alleles on one chromosome. The BAMs of the clones are staged in the task
    // directory as <clone>.bam and <clone>.bam.bai.
    tag "${meta.donor}: ${chrom}"
    label 'read_filter'

    input:
    tuple val(meta), val(chrom_idx), val(chrom), path(vcf), path(tbi), val(samples), path(bams), path(bais)

    output:
    tuple val(meta), val(chrom_idx), path("${meta.donor}.${chrom}.read_metrics.tsv.gz"), emit: metrics

    script:
    def bams_json = JsonOutput.toJson(samples.collectEntries { s -> [(s): ["${s}.bam".toString(), "${s}.bam.bai".toString()]] })
    def carrier   = JsonOutput.toJson([
        carrier_min_alt: params.snv_filter_carrier_min_alt,
        vaf_present    : params.snv_filter_vaf_present,
        min_read_mapq  : params.read_filter_min_read_mapq,
        min_base_qual  : params.read_filter_min_base_qual
    ])
    """
    python ${projectDir}/bin/snv_filter/read_filter.py metrics --vcf ${vcf} --chrom ${chrom} --bams '${bams_json}' \\
        --sex ${meta.sex} --params '${carrier}' --out ${meta.donor}.${chrom}.read_metrics.tsv.gz
    """

    stub:
    """
    touch ${meta.donor}.${chrom}.read_metrics.tsv.gz
    """

}


//
