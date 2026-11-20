// READ_FILTER module

nextflow.enable.dsl = 2

include { paramsJson } from "../../common/utils.nf"

//

process READ_FILTER {

    // Gather: flags, soft-masked VCF of the snv_filter PASS alleles, statistics, summary and ledger
    tag "${meta.donor}"
    label 'read_filter'
    publishDir "${params.output_folder}/${meta.donor}/read_filter", mode: 'copy', pattern: "${meta.donor}.{grch38.read_filter.vcf.gz,grch38.read_filter.vcf.gz.tbi,read_metrics.tsv.gz,read_filter_summary.tsv}"

    input:
    tuple val(meta), path(vcf), path(tbi), path(chunks), path(sf_ledger)   // chunks in VCF order

    output:
    tuple val(meta), path("${meta.donor}.grch38.read_filter.vcf.gz"), path("${meta.donor}.grch38.read_filter.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${meta.donor}.read_metrics.tsv.gz"),     emit: stats
    tuple val(meta), path("${meta.donor}.read_filter_summary.tsv"), emit: summary
    tuple val(meta), path("${meta.donor}.read_filter.tsv"),         emit: ledger

    script:
    def donor = meta.donor
    """
    # ledger steps follow snv_filter's last
    step=\$(awk -F '\\t' '\$2 + 0 > m { m = \$2 + 0 } END { print m + 1 }' ${sf_ledger})
    python ${projectDir}/bin/snv_filter/read_filter.py apply --vcf ${vcf} --chunks ${chunks} --params '${paramsJson('read_filter_')}' \\
        --out ${donor}.grch38.read_filter.vcf.gz --stats ${donor}.read_metrics.tsv.gz --summary ${donor}.read_filter_summary.tsv \\
        --ledger ${donor}.read_filter.tsv --donor ${donor} --ledger-step \$step
    bcftools index --tbi ${donor}.grch38.read_filter.vcf.gz
    cat ${donor}.read_filter_summary.tsv >&2
    """

    stub:
    """
    touch ${meta.donor}.grch38.read_filter.vcf.gz ${meta.donor}.grch38.read_filter.vcf.gz.tbi ${meta.donor}.read_metrics.tsv.gz
    touch ${meta.donor}.read_filter_summary.tsv
    printf '${meta.donor}\\t9\\tread_filter\\tallele\\tretained\\t.\\tsnp\\t.\\t1\\n' > ${meta.donor}.read_filter.tsv
    """

}


//
