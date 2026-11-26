// ALLELE_FATES_* modules: which step removes each allele, one table per filtering step

nextflow.enable.dsl = 2

//

process ALLELE_FATES_SITE_FILTER {

    tag "${meta.donor}"
    label 'bcftools'

    input:
    tuple val(meta), path(joint), path(joint_tbi), path(vcf), path(tbi)
    path(mask)

    output:
    tuple val(meta), path("${meta.donor}.site_filter.tsv.gz"), emit: tsv

    script:
    def q    = '%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER\\t.\\t.\\n'
    def awk  = "${projectDir}/bin/filter_stats/allele_fates_rows.awk"
    def step = params.vqsr_enabled ? 'vqsr' : 'input_filter'
    """
    bcftools isec -C -c none -w1 -Ou ${joint} ${vcf} \\
        | bcftools norm -m -any -Ob -o removed.bcf
    {
        bcftools view -T ^${mask} -Ou removed.bcf | bcftools query -f '${q}' \\
            | awk -v step=${step} -v order=1 -v status=removed -v reason=${step} -f ${awk}
        bcftools view -T ${mask} -Ou removed.bcf | bcftools query -f '${q}' \\
            | awk -v step=${step}_or_site_mask -v order=1 -v status=removed -v reason=${step}_or_site_mask -f ${awk}
    } | gzip > ${meta.donor}.site_filter.tsv.gz
    rm -f removed.bcf
    """

    stub:
    """
    echo | gzip > ${meta.donor}.site_filter.tsv.gz
    """

}


//

process ALLELE_FATES_COVERAGE_FILTER {

    tag "${meta.donor}"
    label 'bcftools'

    input:
    tuple val(meta), path(before), path(before_tbi), path(after), path(after_tbi)

    output:
    tuple val(meta), path("${meta.donor}.coverage_filter.tsv.gz"), emit: tsv

    script:
    def awk = "${projectDir}/bin/filter_stats/allele_fates_rows.awk"
    """
    keys() { bcftools norm -m -any -Ou "\$1" | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' | LC_ALL=C sort -u; }
    LC_ALL=C comm -23 <(keys ${before}) <(keys ${after}) \\
        | awk -F '\\t' -v OFS='\\t' '{ print \$0, ".", ".", "." }' \\
        | awk -v step=allele_trim -v order=4 -v status=removed -v reason=allele_trim -f ${awk} \\
        | gzip > ${meta.donor}.coverage_filter.tsv.gz
    """

    stub:
    """
    echo | gzip > ${meta.donor}.coverage_filter.tsv.gz
    """

}


//

process ALLELE_FATES_CNA_MASK {

    tag "${meta.donor}"
    label 'bcftools'

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("${meta.donor}.cna_mask.tsv.gz"), emit: tsv

    script:
    def q   = '%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER\\t.\\t.\\n'
    def awk = "${projectDir}/bin/filter_stats/allele_fates_rows.awk"
    """
    bcftools norm -m -any -Ou ${vcf} | bcftools view -i 'INFO/AC=0' -Ou | bcftools query -f '${q}' \\
        | awk -v step=cna_mask -v order=5 -v status=removed -v reason=cna_mask -f ${awk} | gzip > ${meta.donor}.cna_mask.tsv.gz
    """

    stub:
    """
    echo | gzip > ${meta.donor}.cna_mask.tsv.gz
    """

}


//

process ALLELE_FATES_SNV_ONLY {

    tag "${meta.donor}"
    label 'bcftools'

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("${meta.donor}.snv_only.tsv.gz"), emit: tsv

    script:
    def q   = '%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER\\t.\\t.\\n'
    def awk = "${projectDir}/bin/filter_stats/allele_fates_rows.awk"
    """
    bcftools norm -m -any -Ou ${vcf} | bcftools view -V snps -i 'INFO/AC>0' -Ou \\
        | bcftools query -f '${q}' \\
        | awk -v step=snv_only -v order=6 -v status=removed -v reason=non_snv -f ${awk} | gzip > ${meta.donor}.snv_only.tsv.gz
    """

    stub:
    """
    echo | gzip > ${meta.donor}.snv_only.tsv.gz
    """

}


//

process ALLELE_FATES_SNV_FILTER {

    tag "${meta.donor}"
    label 'bcftools'

    input:
    tuple val(meta), path(vcf), path(tbi), path(ledger)

    output:
    tuple val(meta), path("${meta.donor}.snv_filter.tsv.gz"), emit: tsv

    script:
    def q   = '%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER\\t%INFO/OLD_MULTI\\t%INFO/OLD_ATOM\\n'
    def awk = "${projectDir}/bin/filter_stats/allele_fates_rows.awk"
    """
    bcftools query -i 'FILTER!="PASS" && INFO/AC>0' -f '${q}' ${vcf} \\
        | awk -v ledger=${ledger} -v snv=1 -v status=removed -f ${awk} | gzip > ${meta.donor}.snv_filter.tsv.gz
    """

    stub:
    """
    echo | gzip > ${meta.donor}.snv_filter.tsv.gz
    """

}


//

process ALLELE_FATES_READ_FILTER {

    tag "${meta.donor}"
    label 'bcftools'

    input:
    tuple val(meta), path(vcf), path(tbi), path(ledger)

    output:
    tuple val(meta), path("${meta.donor}.read_filter.tsv.gz"), emit: tsv

    script:
    def q   = '%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER\\t%INFO/OLD_MULTI\\t%INFO/OLD_ATOM\\n'
    def awk = "${projectDir}/bin/filter_stats/allele_fates_rows.awk"
    """
    bcftools query -i 'FILTER!="PASS" && INFO/AC>0' -f '${q}' ${vcf} \\
        | awk -v ledger=${ledger} -v snv=1 -v status=removed -f ${awk} | gzip > ${meta.donor}.read_filter.tsv.gz
    """

    stub:
    """
    echo | gzip > ${meta.donor}.read_filter.tsv.gz
    """

}


//

process ALLELE_FATES_CLONALITY {

    tag "${meta.donor}"
    label 'bcftools'

    input:
    tuple val(meta), path(rf), path(rf_tbi), path(phylo), path(phylo_tbi), path(ledger), path(report)

    output:
    tuple val(meta), path("${meta.donor}.clonality.tsv.gz"), emit: tsv

    script:
    def q   = '%CHROM\\t%POS\\t%REF\\t%ALT\\t%FILTER\\t%INFO/OLD_MULTI\\t%INFO/OLD_ATOM\\n'
    def awk = "${projectDir}/bin/filter_stats/allele_fates_rows.awk"
    """
    step=\$(awk -F '\\t' '\$3 == "clonality" { print \$2; exit }' ${ledger})
    # SNV alleles in the phylogenetic input
    bcftools norm -m -any -Ou ${phylo} | bcftools query -f '%CHROM:%POS:%REF>%ALT\\n' > phylo_alleles.txt
    {
        bcftools query -i 'FILTER="PASS" && INFO/AC>0' -f '${q}' ${rf} \\
            | awk -v snv=1 -v status=. -v step=. -v order=\$step -v reason=. -f ${awk} \\
            | awk -F '\\t' -v OFS='\\t' '
                FILENAME == ARGV[1] { out[\$1] = 1; next }
                { if (\$6 in out) { \$8 = "phylo_input"; \$9 = "retained" } else { \$8 = "clonality"; \$9 = "removed"; \$10 = "no_clonal_carrier" }; print }
            ' phylo_alleles.txt -
        # alleles added by the override, as their record allele in the joint input
        awk -F '\\t' -v OFS='\\t' -v s=\$step '
            NR == 1 { for (i = 1; i <= NF; i++) c[\$i] = i; next }
            \$c["source"] == "input_vcf" && \$c["phylo"] == "kept" {
                print \$1, \$c["record_pos"], \$c["record_pos"] + length(\$c["record_ref"]) - 1, \$c["record_ref"],
                      \$c["record_alt"], \$1 ":" \$2 ":" \$3 ">" \$4, s, "phylo_input", "rescued", "rescue_sites"
            }' ${report}
    } | gzip > ${meta.donor}.clonality.tsv.gz
    rm -f phylo_alleles.txt
    """

    stub:
    """
    echo | gzip > ${meta.donor}.clonality.tsv.gz
    """

}


//
