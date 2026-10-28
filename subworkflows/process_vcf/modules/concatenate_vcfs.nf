// CONCATENATE_VCFS module

nextflow.enable.dsl = 2

//

process CONCATENATE_VCFS {

    label 'gatk'

    input:
    path(all_files)   // *.vcf.gz + *.vcf.gz.tbi (lifted or passthrough, collected)

    output:
    tuple path("${params.individual}.grch38.vcf.gz"),
          path("${params.individual}.grch38.vcf.gz.tbi"), emit: merged_vcf

    script:
    """
    # Build sorted input list (exclude .tbi files)
    ls *.vcf.gz | grep -v '\\.tbi\$' | sort > input.list

    gatk MergeVcfs \\
        --java-options "-Xmx${(task.memory.toGiga() * 0.85).intValue()}g" \\
        -I input.list \\
        -O ${params.individual}.grch38.vcf.gz
    """

    stub:
    """
    touch ${params.individual}.grch38.vcf.gz
    touch ${params.individual}.grch38.vcf.gz.tbi
    """

}