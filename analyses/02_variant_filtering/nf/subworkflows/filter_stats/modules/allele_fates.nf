// ALLELE_FATES module

nextflow.enable.dsl = 2

//

process ALLELE_FATES {

    // All the per-step tables in one, sorted by position and indexed: tabix <table> chr1:12345-12345 lists every input
    // allele whose record covers that base, with the step that removed it (or 'retained' / 'rescued').
    tag "${meta.donor}"
    label 'bcftools'
    publishDir "${params.output_folder}/${meta.donor}/filter_stats", mode: 'copy'

    input:
    tuple val(meta), path(tables)

    output:
    tuple val(meta), path("${meta.donor}.allele_fates.tsv.gz"), path("${meta.donor}.allele_fates.tsv.gz.tbi"), emit: tsv

    script:
    def donor = meta.donor
    """
    {
        printf '#chrom\\tpos\\tend\\tref\\talt\\tsnv\\tstep_order\\tstep\\tstatus\\treason\\n'
        gzip -dc ${tables} | LC_ALL=C sort -t \$'\\t' -k1,1 -k2,2n -k3,3n -k7,7n -S 2G -T .
    } | bgzip > ${donor}.allele_fates.tsv.gz
    tabix -f -s 1 -b 2 -e 3 -c '#' ${donor}.allele_fates.tsv.gz
    # alleles per step and status
    gzip -dc ${donor}.allele_fates.tsv.gz | awk -F '\\t' 'NR > 1 { n[\$7 "\\t" \$8 "\\t" \$9]++ } END { for (k in n) print k "\\t" n[k] }' \\
        | sort -k1,1n >&2
    """

    stub:
    """
    touch ${meta.donor}.allele_fates.tsv.gz ${meta.donor}.allele_fates.tsv.gz.tbi
    """

}


//
