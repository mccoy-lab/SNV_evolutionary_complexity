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
    # Drop variant records with no usable PLs. GATK 4.6.2 also clears PLs
    # from no-call genotypes with DP=0 and GQ=0 during allele subsetting.
    # The gVCF merger makes genotypes no-call before this step, so those
    # PLs cannot rescue a site. Use sample-wise & and | inside N_PASS.
    # Missing DP/GQ is not explicit zero; reference blocks stay untouched.
    no_pl='N_ALT>1 && N_PASS(FMT/PL[:0]!="." & (FMT/DP!=0 | FMT/GQ!=0))==0'
    bcftools view -e "\$no_pl" -Oz -o pl_filtered.g.vcf.gz ${combined_gvcf}
    bcftools index -t pl_filtered.g.vcf.gz
    echo "Dropped \$(bcftools view -H -i "\$no_pl" ${combined_gvcf} | wc -l) record(s) without usable PLs." >&2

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
