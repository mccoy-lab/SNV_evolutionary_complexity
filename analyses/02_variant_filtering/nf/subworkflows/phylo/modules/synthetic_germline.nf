// SYNTHETIC_GERMLINE module

nextflow.enable.dsl = 2

//

process SYNTHETIC_GERMLINE {

    // The phylogeny VCF plus a synthetic germline sample (0/0 at every record), to root the tree
    tag "${meta.donor}"
    label 'pgermlinepoly'
    publishDir "${params.output_folder}/${meta.donor}/phylo", mode: 'copy'

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("${meta.donor}.grch38.snv_pass.synthetic_germline.vcf.gz"), path("${meta.donor}.grch38.snv_pass.synthetic_germline.vcf.gz.tbi"), emit: vcf

    script:
    def donor = meta.donor
    """
    bcftools view ${vcf} \\
        | python ${projectDir}/bin/phylo/synthetic_germline.py --sample synthetic_germline --gq ${params.synthetic_germline_gq} \\
        | bcftools +fill-tags -Oz -o ${donor}.grch38.snv_pass.synthetic_germline.vcf.gz -- -t AC,AN
    bcftools index --tbi ${donor}.grch38.snv_pass.synthetic_germline.vcf.gz
    """

    stub:
    """
    touch ${meta.donor}.grch38.snv_pass.synthetic_germline.vcf.gz ${meta.donor}.grch38.snv_pass.synthetic_germline.vcf.gz.tbi
    """

}


//
