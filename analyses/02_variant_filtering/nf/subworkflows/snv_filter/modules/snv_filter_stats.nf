// SNV_FILTER_STATS module

nextflow.enable.dsl = 2

include { paramsJson } from "../../common/utils.nf"

//

process SNV_FILTER_STATS {

    // Scatter: per-site statistics and raw p-values for one chromosome (no flags)
    tag "${meta.donor}: ${chrom}"
    label 'pgermlinepoly'

    input:
    tuple val(meta), val(chrom_idx), val(chrom), path(vcf), path(tbi), path(cna_mask)
    tuple path(pon), path(pon_tbi)

    output:
    tuple val(meta), val(chrom_idx), path("${meta.donor}.${chrom}.snv_filter_stats.npz"), emit: stats

    script:
    def out = "${meta.donor}.${chrom}"
    """
    # the PON match uses the allele as well as the position; indels and '*' alleles are removed again as a safeguard
    bcftools annotate -r ${chrom} -a ${pon} -m +PON -Ou ${vcf} \\
        | bcftools view -v snps -Ob -o ${out}.input.bcf
    # sites on this chromosome (from the index), for the progress percentage and ETA in the log
    n=\$(bcftools index -s ${vcf} | awk -v c=${chrom} '\$1 == c {print \$3}')
    python ${projectDir}/bin/snv_filter/snv_filter.py stats --vcf ${out}.input.bcf --out ${out}.snv_filter_stats.npz --sex ${meta.sex} \\
        --params '${paramsJson('snv_filter_')}' --cna-mask ${cna_mask} --expected \${n:-0}
    rm -f ${out}.input.bcf
    """

    stub:
    """
    touch ${meta.donor}.${chrom}.snv_filter_stats.npz
    """

}


//
