// CLONALITY_COUNTS module

nextflow.enable.dsl = 2

//

process CLONALITY_COUNTS {

    // Per clone and PASS autosomal SNV: alt reads and depth (DP, or ref + alt where DP is missing), where alt >= min_alt
    tag "${meta.donor}"
    label 'bcftools'

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("${meta.donor}.clonality_counts.tsv.gz"), path("${meta.donor}.samples.txt"), emit: counts

    script:
    def donor = meta.donor
    """
    bcftools query -l ${vcf} > ${donor}.samples.txt
    bcftools view -f PASS -Ou ${vcf} \\
        | bcftools query -f '[%CHROM\\t%POS\\t%SAMPLE\\t%GT\\t%AD\\t%DP\\n]' \\
        | awk -F '\\t' -v OFS='\\t' -v m=${params.clonality_min_alt} '
            \$1 !~ /^(chr)?([1-9]|1[0-9]|2[0-2])\$/ || \$4 ~ /[.]/ { next }
            {
                split(\$5, ad, ",")
                if (ad[2] == "." || ad[2] + 0 < m) next
                nr = (\$6 == ".") ? ad[1] + ad[2] : \$6 + 0
                if (nr < ad[2] + 0) nr = ad[2] + 0
                print \$1, \$2, \$3, ad[2], nr
            }' \\
        | gzip > ${donor}.clonality_counts.tsv.gz
    echo "\$(gzip -dc ${donor}.clonality_counts.tsv.gz | wc -l) clone-site counts with >= ${params.clonality_min_alt} alt reads" >&2
    """

    stub:
    """
    echo | gzip > ${meta.donor}.clonality_counts.tsv.gz
    printf 'cloneA\\ncloneB\\n' > ${meta.donor}.samples.txt
    """

}


//
