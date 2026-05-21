// MERGE_BATCHES module

nextflow.enable.dsl = 2

//

process MERGE_BATCHES {

    tag "${interval_name}"
    label 'gatk'

    input:
    tuple val(interval_name), path(batch_vcfs), path(batch_tbis)

    output:
    tuple val(interval_name),
        path("${interval_name}.vcf.gz"),
        path("${interval_name}.vcf.gz.tbi"), emit: merged_vcf

    script:
    """
    ls *.vcf.gz | grep -v '\\.tbi\$' | sort > input.list

    if [ \$(wc -l < input.list) -eq 1 ]; then
        cp \$(cat input.list) ${interval_name}.vcf.gz
    else
        bcftools merge -Oz -o ${interval_name}.vcf.gz -l input.list
    fi

    bcftools index -t ${interval_name}.vcf.gz
    """

    stub:
    """
    touch ${interval_name}.vcf.gz
    touch ${interval_name}.vcf.gz.tbi
    """

}


//
