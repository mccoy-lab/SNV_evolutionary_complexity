// UNION_SITES module

nextflow.enable.dsl = 2

//

process UNION_SITES {

    tag "${interval_name}"
    label 'gatk'

    input:
    tuple val(interval_name), path(batch_vcfs), path(batch_tbis)

    output:
    tuple val(interval_name),
        path("${interval_name}.sites.vcf.gz"),
        path("${interval_name}.sites.vcf.gz.tbi"), emit: sites_vcf

    script:
    """
    ls *.vcf.gz | grep -v '\\.tbi\$' | sort > input.list

    if [ \$(wc -l < input.list) -eq 1 ]; then
        bcftools view -G -Oz -o ${interval_name}.sites.vcf.gz \$(cat input.list)
    else
        bcftools merge -m none --info-rules - -Oz -l input.list \\
            | bcftools view -G -Oz -o ${interval_name}.sites.vcf.gz
    fi

    bcftools index -t ${interval_name}.sites.vcf.gz
    """

    stub:
    """
    touch ${interval_name}.sites.vcf.gz
    touch ${interval_name}.sites.vcf.gz.tbi
    """

}


//
