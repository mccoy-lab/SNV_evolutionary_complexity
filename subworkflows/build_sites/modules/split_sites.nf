// SPLIT_SITES module (sites falling in one scatter interval)

nextflow.enable.dsl = 2

//

process SPLIT_SITES {

    tag "${interval_name}"
    label 'forcecall'

    input:
    tuple val(interval_name), path(interval_file)
    tuple path(sites_vcf), path(sites_tbi)

    output:
    tuple val(interval_name),
        path("${interval_name}.sites.vcf.gz"),
        path("${interval_name}.sites.vcf.gz.tbi"), emit: interval_sites, optional: true

    script:
    """
    # Picard interval_list (1-based, inclusive) -> CHROM START END regions
    grep -v '^@' ${interval_file} | cut -f1-3 > regions.tsv

    bcftools view -R regions.tsv -Oz -o ${interval_name}.sites.vcf.gz ${sites_vcf}

    if [ "\$(bcftools view -H ${interval_name}.sites.vcf.gz | head -1 | wc -l)" -eq 0 ]; then
        # No site in this interval — emit nothing so no job is spawned for it.
        echo "No sites in ${interval_name}; skipping." >&2
        rm -f ${interval_name}.sites.vcf.gz
        exit 0
    fi
    bcftools index -t ${interval_name}.sites.vcf.gz
    """

    stub:
    """
    touch ${interval_name}.sites.vcf.gz ${interval_name}.sites.vcf.gz.tbi
    """

}


//
