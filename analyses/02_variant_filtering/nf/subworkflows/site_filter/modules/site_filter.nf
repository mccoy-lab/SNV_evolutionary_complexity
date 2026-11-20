// SITE_FILTER module

nextflow.enable.dsl = 2

//

process SITE_FILTER {

    // Drops VQSR non-PASS records and records starting in the site mask; every later step reads this VCF
    tag "${meta.donor}"
    label 'bcftools'

    input:
    tuple val(meta), path(vcf), path(tbi)
    path(mask)

    output:
    tuple val(meta), path("${meta.donor}.grch38.site_filter.vcf.gz"), path("${meta.donor}.grch38.site_filter.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${meta.donor}.site_filter.tsv"), emit: ledger

    script:
    def donor  = meta.donor
    def ledger = "${projectDir}/bin/common/ledger_alleles.sh"
    """
    bcftools view -f PASS -T ^${mask} --threads ${task.cpus} -Oz -o ${donor}.grch38.site_filter.vcf.gz ${vcf}
    bcftools index --tbi --threads ${task.cpus} ${donor}.grch38.site_filter.vcf.gz

    # ledger, steps 0-2: input alleles; removed by VQSR; removed by the site mask (PASS records only); retained
    L="bash ${ledger}"
    {
        \$L ${vcf} ${donor} 0 input retained input
        \$L ${vcf} ${donor} 1 vqsr removed vqsr -i 'FILTER!="PASS"'
        \$L ${vcf} ${donor} 2 site_mask removed site_mask -f PASS -T ${mask}
        \$L ${donor}.grch38.site_filter.vcf.gz ${donor} 2 site_mask retained .
    } > ${donor}.site_filter.tsv
    """

    stub:
    """
    touch ${meta.donor}.grch38.site_filter.vcf.gz ${meta.donor}.grch38.site_filter.vcf.gz.tbi
    printf '${meta.donor}\\t0\\tinput\\tallele\\tretained\\tinput\\tsnp\\t.\\t1\\n' > ${meta.donor}.site_filter.tsv
    """

}


//
