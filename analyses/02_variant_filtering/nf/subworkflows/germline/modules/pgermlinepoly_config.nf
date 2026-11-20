// PGERMLINEPOLY_CONFIG module

nextflow.enable.dsl = 2

import groovy.json.JsonOutput

//

process PGERMLINEPOLY_CONFIG {

    // The per-donor config of pGermlinePoly
    tag "${meta.donor}"
    label 'pgermlinepoly'

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("${meta.donor}.pgermlinepoly.yaml"), emit: yaml

    script:
    def annotations = JsonOutput.toJson(params.pgermlinepoly_annotations)
    """
    bcftools query -l ${vcf} > clones.txt
    python ${projectDir}/bin/germline/pgp_config.py \\
        --donor ${meta.donor} \\
        --sex ${meta.sex} \\
        --age ${meta.age ?: 0} \\
        --annotations '${annotations}' \\
        --clones clones.txt \\
        --out ${meta.donor}.pgermlinepoly.yaml
    """

    stub:
    """
    touch ${meta.donor}.pgermlinepoly.yaml
    """

}


//
