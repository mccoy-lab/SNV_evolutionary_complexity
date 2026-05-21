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
    ulimit -n 65536 || true

    ls *.vcf.gz | grep -v '\\.tbi\$' | sort > input.list
    n=\$(wc -l < input.list)

    if [ \$n -eq 1 ]; then
        cp \$(cat input.list) ${interval_name}.vcf.gz
    elif [ \$n -le 100 ]; then
        bcftools merge -Oz -o ${interval_name}.vcf.gz -l input.list
    else
        # Hierarchical merge: chunks of 100, then merge the chunks.
        mkdir -p chunks
        split -l 100 -d -a 4 input.list chunks/c_
        : > level1.list
        for f in chunks/c_*; do
            out=\${f}.vcf.gz
            if [ \$(wc -l < \$f) -eq 1 ]; then
                cp \$(cat \$f) \$out
            else
                bcftools merge -Oz -o \$out -l \$f
            fi
            bcftools index -t \$out
            echo \$out >> level1.list
        done
        bcftools merge -Oz -o ${interval_name}.vcf.gz -l level1.list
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
