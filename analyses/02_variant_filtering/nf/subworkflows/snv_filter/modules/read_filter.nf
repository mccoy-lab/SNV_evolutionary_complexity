// READ_FILTER module

nextflow.enable.dsl = 2

include { paramsGroup } from "../../common/utils.nf"

import groovy.json.JsonOutput

//

process READ_FILTER {

    // Gather: flags, soft-masked VCF of the snv_filter PASS alleles, statistics, summary and ledger
    tag "${meta.donor}"
    label 'read_filter'
    publishDir "${params.output_folder}/${meta.donor}/read_filter", mode: 'copy', pattern: "${meta.donor}.{grch38.read_filter.vcf.gz,grch38.read_filter.vcf.gz.tbi,read_metrics.tsv.gz,read_filter_summary.tsv,read_filter_settings.json}"

    input:
    tuple val(meta), path(vcf), path(tbi), path(chunks), path(sf_ledger)   // chunks in VCF order

    output:
    tuple val(meta), path("${meta.donor}.grch38.read_filter.vcf.gz"), path("${meta.donor}.grch38.read_filter.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${meta.donor}.read_metrics.tsv.gz"),     emit: stats
    tuple val(meta), path("${meta.donor}.read_filter_summary.tsv"), emit: summary
    tuple val(meta), path("${meta.donor}.read_filter.tsv"),         emit: ledger
    tuple val(meta), path("${meta.donor}.read_filter_settings.json"), emit: settings   // as applied, with the donor's min_mut_reads

    script:
    def donor    = meta.donor
    // read_filter settings, plus the snv_filter carrier definition (min_mut_reads auto models called private SNVs)
    def settings = JsonOutput.toJson(paramsGroup('read_filter_') + [
        carrier_min_alt: params.snv_filter_carrier_min_alt,
        vaf_present    : params.snv_filter_vaf_present
    ])
    """
    # ledger steps follow snv_filter's last
    step=\$(awk -F '\\t' '\$2 + 0 > m { m = \$2 + 0 } END { print m + 1 }' ${sf_ledger})
    python ${projectDir}/bin/snv_filter/read_filter.py apply --vcf ${vcf} --chunks ${chunks} --params '${settings}' \\
        --out ${donor}.grch38.read_filter.vcf.gz --stats ${donor}.read_metrics.tsv.gz --summary ${donor}.read_filter_summary.tsv \\
        --settings-out ${donor}.read_filter_settings.json --ledger ${donor}.read_filter.tsv --donor ${donor} --ledger-step \$step
    bcftools index --tbi ${donor}.grch38.read_filter.vcf.gz
    cat ${donor}.read_filter_summary.tsv >&2
    """

    stub:
    """
    touch ${meta.donor}.grch38.read_filter.vcf.gz ${meta.donor}.grch38.read_filter.vcf.gz.tbi ${meta.donor}.read_metrics.tsv.gz
    touch ${meta.donor}.read_filter_summary.tsv
    echo '{"min_mut_reads": 3}' > ${meta.donor}.read_filter_settings.json
    printf '${meta.donor}\\t9\\tread_filter\\tallele\\tretained\\t.\\tsnp\\t.\\t1\\n' > ${meta.donor}.read_filter.tsv
    """

}


//
