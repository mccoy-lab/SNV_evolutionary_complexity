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
        path("${interval_name}.sites.vcf.gz.tbi"), emit: sites_vcf, optional: true

    script:
    """
    ls *.vcf.gz | grep -v '\\.tbi\$' | sort > all.list

    # Drop header-only (zero-record) VCFs — bcftools 1.21 merge crashes on them,
    # emitting a truncated stream that breaks the downstream `bcftools view`.
    : > input.list
    while read -r f; do
        if [ "\$(bcftools view -H "\$f" 2>/dev/null | head -1 | wc -l)" -gt 0 ]; then
            echo "\$f" >> input.list
        fi
    done < all.list

    n=\$(wc -l < input.list)

    if [ \$n -eq 0 ]; then
        # No variant sites in any batch for this interval — emit nothing.
        # The optional output drops this interval so HAPLOTYPECALLER_GGA and
        # MERGE_BATCHES never see it.
        echo "All inputs for ${interval_name} are header-only; skipping." >&2
        exit 0
    fi

    if [ \$n -eq 1 ]; then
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
