// PGERMLINEPOLY_CHROM module

nextflow.enable.dsl = 2

//

process PGERMLINEPOLY_CHROM {

    // pGermlinePoly on one chromosome, with the modes and options of the pgermlinepoly_* params
    tag "${meta.donor}: ${chrom}"
    label 'pgermlinepoly'

    input:
    tuple val(meta), val(chrom_idx), val(chrom), path(vcf), path(tbi), path(config)

    output:
    tuple val(meta), val(chrom_idx), path("${meta.donor}.${chrom}.pgermlinepoly.vcf.gz"), path("${meta.donor}.${chrom}.pgermlinepoly.vcf.gz.tbi"), emit: vcf

    script:
    def modes = params.pgermlinepoly_modes.collect { "--${it}" }.join(' ')
    def opts  = [
        "--eps ${params.pgermlinepoly_eps}",
        "--delta ${params.pgermlinepoly_delta}",
        "--max-iter ${params.pgermlinepoly_max_iter}",
        "--algo ${params.pgermlinepoly_algo}",
        params.pgermlinepoly_reorient ? "--reorient" : "--no-reorient",
        params.pgermlinepoly_anno_std ? "--anno-std" : ""
    ].join(' ')
    def out = "${meta.donor}.${chrom}"
    """
    # pGermlinePoly has no region option, so the chromosome is written to its own input file
    bcftools view -r ${chrom} -Oz -o ${out}.input.vcf.gz ${vcf}
    # the annotated VCF goes to stdout and is bgzipped by bcftools; progress bars and warnings go to stderr
    pGermlinePoly -v ${out}.input.vcf.gz -c ${config} ${modes} ${opts} -t ${task.cpus} \\
        --logfile ${out}.pgermlinepoly.log -o - \\
        | bcftools view -Oz -o ${out}.pgermlinepoly.vcf.gz
    bcftools index --tbi ${out}.pgermlinepoly.vcf.gz
    rm -f ${out}.input.vcf.gz
    """

    stub:
    """
    touch ${meta.donor}.${chrom}.pgermlinepoly.vcf.gz ${meta.donor}.${chrom}.pgermlinepoly.vcf.gz.tbi
    """

}


//
