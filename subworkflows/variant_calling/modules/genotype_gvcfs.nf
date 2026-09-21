// GENOTYPE_GVCFS module (discovery pass)

nextflow.enable.dsl = 2

//

process GENOTYPE_GVCFS {

    tag "${batch_id}: ${interval_name}"
    label 'gatk'

    input:
    tuple val(batch_id), val(interval_name), path(combined_gvcf), path(combined_gvcf_tbi)
    tuple path(ref), path(ref_fai), path(ref_dict)

    output:
    tuple val(batch_id),
        val(interval_name),
        path("${batch_id}.${interval_name}.vcf.gz"),
        path("${batch_id}.${interval_name}.vcf.gz.tbi"), emit: multisample_vcf

    script:
    """
    # Drop variant records where no genotype carries PLs (e.g. highly
    # multi-allelic force-called sites): GenotypeGVCFs crashes on them
    # ("must contain at least one genotype with likelihoods") instead of
    # skipping them. Reference blocks are left untouched.
    no_pl='N_ALT>1 && N_PASS(FMT/PL[:0]!=".")==0'
    bcftools view -e "\$no_pl" -Oz -o pl_filtered.g.vcf.gz ${combined_gvcf}
    bcftools index -t pl_filtered.g.vcf.gz
    echo "Dropped \$(bcftools view -H -i "\$no_pl" ${combined_gvcf} | wc -l) record(s) without PLs." >&2

    gatk GenotypeGVCFs \\
        --java-options "-Xmx${(task.memory.toGiga() * 0.85).intValue()}g" \\
        -R ${ref} \\
        -V pl_filtered.g.vcf.gz \\
        -O ${batch_id}.${interval_name}.vcf.gz
    """

    stub:
    """
    touch ${batch_id}.${interval_name}.vcf.gz
    touch ${batch_id}.${interval_name}.vcf.gz.tbi
    """

}


//
