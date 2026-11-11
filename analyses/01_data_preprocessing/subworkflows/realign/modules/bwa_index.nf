// BWA_INDEX module

nextflow.enable.dsl = 2

//

process BWA_INDEX {

    label 'bwa'

    input:
    path(ref)

    output:
    tuple path(ref),
          path("${ref}.fai"),
          path("${ref}.amb"),
          path("${ref}.ann"),
          path("${ref}.bwt"),
          path("${ref}.pac"),
          path("${ref}.sa"), emit: indexed_ref

    script:
    """
    bwa index ${ref}
    samtools faidx ${ref}
    """

    stub:
    """
    touch ${ref}.fai ${ref}.amb ${ref}.ann ${ref}.bwt ${ref}.pac ${ref}.sa
    """

}


//
