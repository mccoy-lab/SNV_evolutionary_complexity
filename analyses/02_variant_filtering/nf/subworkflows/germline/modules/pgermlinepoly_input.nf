// PGERMLINEPOLY_INPUT module

nextflow.enable.dsl = 2

//

process PGERMLINEPOLY_INPUT {

    // pGermlinePoly reads only biallelic SNP records, so multiallelic records are split into one biallelic record
    // per ALT allele. An SNV sharing a record with a deletion keeps the deletion's long REF after the split (e.g.
    // CGTG>AGTG); norm --atomize trims it to the one changed base (C>A), shifting POS if needed.
    tag "${meta.donor}"
    label 'pgermlinepoly'

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("${meta.donor}.grch38.cna_mask.split_snv.vcf.gz"), path("${meta.donor}.grch38.cna_mask.split_snv.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("${meta.donor}.snv_only.tsv"), emit: ledger

    script:
    def donor  = meta.donor
    def ledger = "${projectDir}/bin/common/ledger_alleles.sh"
    """
    bcftools norm -m -any --old-rec-tag OLD_MULTI --threads ${task.cpus} -Ou ${vcf} \\
        | bcftools view -v snps -Ou \\
        | bcftools norm --atomize --old-rec-tag OLD_ATOM -Ov \\
        | awk -f ${projectDir}/bin/germline/zero_missing_ad.awk \\
        | bcftools +fill-tags -Oz -o ${donor}.grch38.cna_mask.split_snv.vcf.gz -- -t 'INFO/DP:1=int(sum(FMT/DP))'
    bcftools index --tbi --threads ${task.cpus} ${donor}.grch38.cna_mask.split_snv.vcf.gz
    echo "\$(bcftools index -n ${donor}.grch38.cna_mask.split_snv.vcf.gz) biallelic SNV records" >&2

    # ledger, step 6: non-SNV alleles removed (indel, MNP, '*')
    {
        bash ${ledger} ${vcf} ${donor} 6 snv_only removed non_snv -V snps -i 'INFO/AC>0'
        bash ${ledger} ${donor}.grch38.cna_mask.split_snv.vcf.gz ${donor} 6 snv_only retained . -i 'INFO/AC>0'
    } > ${donor}.snv_only.tsv
    """

    stub:
    """
    touch ${meta.donor}.grch38.cna_mask.split_snv.vcf.gz ${meta.donor}.grch38.cna_mask.split_snv.vcf.gz.tbi
    printf '${meta.donor}\\t6\\tsnv_only\\tallele\\tretained\\t.\\tsnp\\t.\\t1\\n' > ${meta.donor}.snv_only.tsv
    """

}


//
