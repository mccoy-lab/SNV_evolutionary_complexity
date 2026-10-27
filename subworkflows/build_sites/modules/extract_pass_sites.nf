// EXTRACT_PASS_SITES module (one set of existing calls -> unique PASS sites)

nextflow.enable.dsl = 2

//

process EXTRACT_PASS_SITES {

    tag "${call_name}"
    label 'forcecall'

    input:
    tuple val(call_name), path(vcf)
    tuple path(ref), path(fai), path(dict)

    output:
    path("${call_name}.pass_sites.tsv"), emit: sites_tsv

    script:
    """
    # Records whose FILTER matches params.existing_calls_filter, sites only; one ALT per record,
    # left-aligned and trimmed against the reference (sites whose REF does not match the reference are
    # dropped: a wrong genome build shows up as an empty site list); restricted to params.variant_types;
    # written as unique CHROM POS REF ALT.
    bcftools view -G -f '${params.existing_calls_filter}' ${vcf} \\
        | bcftools norm -f ${ref} -c x -m -any \\
        | bcftools view -v ${params.variant_types} \\
        | bcftools query -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' \\
        | sort -u > ${call_name}.pass_sites.tsv

    echo "${call_name}: \$(wc -l < ${call_name}.pass_sites.tsv) unique ${params.variant_types} alleles with FILTER=${params.existing_calls_filter}" >&2
    """

    stub:
    """
    touch ${call_name}.pass_sites.tsv
    """

}


//
