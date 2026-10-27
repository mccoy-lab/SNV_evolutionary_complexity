// COMPUTE_GL module (genotype likelihoods of all clones at the sites of one interval)

nextflow.enable.dsl = 2

//

process COMPUTE_GL {

    tag "${interval_name}"
    label 'forcecall'

    input:
    tuple val(interval_name), path(sites), path(sites_tbi), val(clones), path(counts)
    tuple path(ref), path(fai), path(dict)

    output:
    tuple val(interval_name),
        path("${interval_name}.forcecalled.vcf.gz"),
        path("${interval_name}.forcecalled.vcf.gz.tbi"), emit: multisample_vcf

    script:
    """
    # clone<TAB>counts file; counts files are named <clone>.<interval>.counts.tsv.gz
    for f in *.counts.tsv.gz; do
        printf '%s\\t%s\\n' "\${f%%.*}" "\$f"
    done > manifest.tsv

    python ${projectDir}/bin/genotype_likelihoods/compute_gl.py \\
        --sites ${sites} \\
        --manifest manifest.tsv \\
        --fai ${fai} \\
        --out ${interval_name}.forcecalled.vcf.gz \\
        --ploidy ${params.ploidy} \\
        --gl-model ${params.gl_model} \\
        --gl-epsilon ${params.gl_epsilon} \\
        --mismap-floor-log10 ${params.mismap_floor_log10} \\
        --squash-bq-below ${params.squash_bq_below}

    bcftools index -t ${interval_name}.forcecalled.vcf.gz
    """

    stub:
    """
    touch ${interval_name}.forcecalled.vcf.gz ${interval_name}.forcecalled.vcf.gz.tbi
    """

}


//
