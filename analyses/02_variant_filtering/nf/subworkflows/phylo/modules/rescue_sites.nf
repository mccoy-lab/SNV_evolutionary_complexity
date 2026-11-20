// RESCUE_SITES module

nextflow.enable.dsl = 2

//

process RESCUE_SITES {

    // The donor's site-wise override alleles (params.rescue_sites, validated at startup); header only if none
    tag "${meta.donor}"
    label 'bcftools'

    input:
    val(meta)

    output:
    tuple val(meta), path("${meta.donor}.rescue_sites.tsv"), emit: tsv

    script:
    def rows = meta.rescue.collect { "printf '%s\\n' '${it}'" }.join('\n    ')
    """
    printf 'chrom\\tpos\\tref\\talt\\n' > ${meta.donor}.rescue_sites.tsv
    { ${rows ?: ':'}; } >> ${meta.donor}.rescue_sites.tsv
    """

    stub:
    """
    printf 'chrom\\tpos\\tref\\talt\\n' > ${meta.donor}.rescue_sites.tsv
    """

}


//
