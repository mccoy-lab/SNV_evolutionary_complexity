// SAMPLE_QC module

nextflow.enable.dsl = 2

import groovy.json.JsonOutput

//

process SAMPLE_QC {

    // Per-clone summary of the phylogenetic input, with robust z-scores and a neighbour-joining tree (Hamming
    // distance) to spot outlier clones. Nothing is removed; it only reports.
    tag "${meta.donor}"
    label 'sample_qc'
    publishDir "${params.output_folder}/${meta.donor}/filter_stats/sample_qc", mode: 'copy'

    input:
    tuple val(meta), path(vcf), path(tbi), path(coverage), path(sensitivity), path(ascat), path(clonality)

    output:
    tuple val(meta), path("${meta.donor}.sample_qc.tsv"), path("${meta.donor}.nj.nwk"), path("${meta.donor}.sample_qc.pdf"), emit: qc

    script:
    def donor    = meta.donor
    def settings = JsonOutput.toJson([
        carrier_min_alt: params.snv_filter_carrier_min_alt,
        vaf_present    : params.snv_filter_vaf_present,
        z_cutoff       : params.sample_qc_z_cutoff,
        tree_min_carriers: params.sample_qc_tree_min_carriers
    ])
    """
    python ${projectDir}/bin/phylo/sample_qc.py --vcf ${vcf} --donor ${donor} \\
        --sex ${meta.sex} --params '${settings}' \\
        --coverage ${coverage} --sensitivity ${sensitivity} --ascat ${ascat} \\
        --clonality ${clonality} \\
        --out-tsv ${donor}.sample_qc.tsv --out-nwk ${donor}.nj.nwk --out-pdf ${donor}.sample_qc.pdf
    """

    stub:
    """
    touch ${meta.donor}.sample_qc.tsv ${meta.donor}.nj.nwk ${meta.donor}.sample_qc.pdf
    """

}


//
