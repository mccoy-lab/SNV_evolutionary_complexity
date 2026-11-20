// SNV_FILTER module

nextflow.enable.dsl = 2

include { paramsJson } from "../../common/utils.nf"

//

process SNV_FILTER {

    // Gather: BH over every site, flags, soft-masked VCF, statistics, summary and ledger
    tag "${meta.donor}"
    label 'pgermlinepoly'
    publishDir "${params.output_folder}/${meta.donor}/snv_filter", mode: 'copy', pattern: "${meta.donor}.{grch38.snv_filter.vcf.gz,grch38.snv_filter.vcf.gz.tbi,snv_filter_sites.tsv.gz,snv_filter_summary.tsv,sensitivity.tsv}"

    input:
    tuple val(meta), path(stats), path(vcf), path(tbi)   // stats in VCF order
    tuple path(pon), path(pon_tbi)

    output:
    tuple val(meta), path("${meta.donor}.grch38.snv_filter.vcf.gz"), path("${meta.donor}.grch38.snv_filter.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${meta.donor}.snv_filter_sites.tsv.gz"), emit: sites
    tuple val(meta), path("${meta.donor}.snv_filter_summary.tsv"),  emit: summary
    tuple val(meta), path("${meta.donor}.sensitivity.tsv"),         emit: sensitivity
    tuple val(meta), path("${meta.donor}.snv_filter.tsv"),          emit: ledger

    script:
    def donor = meta.donor
    """
    bcftools annotate -a ${pon} -m +PON -Ou ${vcf} \\
        | bcftools view -v snps -Ob -o ${donor}.input.bcf
    python ${projectDir}/bin/snv_filter/snv_filter.py apply --vcf ${donor}.input.bcf --chunks ${stats} --out ${donor}.grch38.snv_filter.vcf.gz \\
        --stats ${donor}.snv_filter_sites.tsv.gz --summary ${donor}.snv_filter_summary.tsv --params '${paramsJson('snv_filter_')}' \\
        --sensitivity ${donor}.sensitivity.tsv --ledger ${donor}.snv_filter.tsv --donor ${donor} --ledger-step 8
    bcftools index --tbi --threads ${task.cpus} ${donor}.grch38.snv_filter.vcf.gz
    rm -f ${donor}.input.bcf
    cat ${donor}.snv_filter_summary.tsv >&2
    """

    stub:
    """
    touch ${meta.donor}.grch38.snv_filter.vcf.gz ${meta.donor}.grch38.snv_filter.vcf.gz.tbi ${meta.donor}.snv_filter_sites.tsv.gz
    touch ${meta.donor}.snv_filter_summary.tsv ${meta.donor}.sensitivity.tsv
    printf '${meta.donor}\\t8\\tsnv_filter\\tallele\\tretained\\t.\\tsnp\\t.\\t1\\n' > ${meta.donor}.snv_filter.tsv
    """

}


//
