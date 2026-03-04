// CREATE_REFERENCE_INDEX module

nextflow.enable.dsl = 2

//

process CREATE_REFERENCE_INDEX {

    label 'gatk'

    input:
    path(ref)

    output:
    path("*.fai"),  emit: fai
    path("*.dict"), emit: dict

    script:
    """
    samtools faidx ${ref}
    gatk CreateSequenceDictionary \\
        -R ${ref} \\
        -O ${ref.baseName}.dict
    """

    stub:
    """
    touch ${ref}.fai
    touch ${ref.baseName}.dict
    """

}


//
