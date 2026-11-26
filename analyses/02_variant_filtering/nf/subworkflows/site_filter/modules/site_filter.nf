// SITE_FILTER module

nextflow.enable.dsl = 2

//

process SITE_FILTER {

    // Drops VQSR non-PASS records (with VQSR off: the joint VCF's own non-PASS records, keeping unfiltered '.' ones)
    // and records starting in the site mask; every later step reads this VCF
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
    // ApplyVQSR writes PASS on every record it accepts; the raw joint VCF leaves unfiltered records as '.', which
    // -f PASS alone would drop. drop: the records the FILTER step removes (the complement of keep)
    def step   = params.vqsr_enabled ? 'vqsr' : 'input_filter'
    def keep   = params.vqsr_enabled ? 'PASS' : '.,PASS'
    def drop   = params.vqsr_enabled ? """-i 'FILTER!="PASS"'""" : """-e 'FILTER="PASS" || FILTER="."'"""
    """
    bcftools view -f ${keep} -T ^${mask} --threads ${task.cpus} -Oz -o ${donor}.grch38.site_filter.vcf.gz ${vcf}
    bcftools index --tbi --threads ${task.cpus} ${donor}.grch38.site_filter.vcf.gz

    # ledger, steps 0-2: input alleles; removed by VQSR (or the joint VCF's own FILTER); removed by the site mask
    # (kept-FILTER records only); retained
    L="bash ${ledger}"
    {
        \$L ${vcf} ${donor} 0 input retained input
        \$L ${vcf} ${donor} 1 ${step} removed ${step} ${drop}
        \$L ${vcf} ${donor} 2 site_mask removed site_mask -f ${keep} -T ${mask}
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
