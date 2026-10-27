// GENOTYPE_GVCFS_FORCED module (joint genotyping restricted to the given alleles)

nextflow.enable.dsl = 2

//

process GENOTYPE_GVCFS_FORCED {

    tag "${batch_id}: ${interval_name}"
    label 'gatk'
    publishDir "${params.output_folder}/${params.individual}/gatk_forced", mode: 'copy',
        pattern: "*.{denovo,missing}.vcf.gz"

    input:
    tuple val(batch_id), val(interval_name), path(combined_gvcf), path(combined_gvcf_tbi),
        path(sites_vcf), path(sites_tbi)
    tuple path(ref), path(ref_fai), path(ref_dict)

    output:
    tuple val(batch_id),
        val(interval_name),
        path("${batch_id}.${interval_name}.vcf.gz"),
        path("${batch_id}.${interval_name}.vcf.gz.tbi"), emit: multisample_vcf
    path "${batch_id}.${interval_name}.{denovo,missing}.vcf.gz", emit: qc

    script:
    // By default GenotypeGVCFs drops a site whose QUAL is below the call-confidence threshold (30).
    // Passing the given sites as --force-output-intervals switches those sites to
    // EMIT_ALL_ACTIVE_SITES, so every given allele is output whatever its confidence.
    def force_args = params.gga_force_output ? "--force-output-intervals sites.bed" : ""
    """
    # Same pre-filter as GENOTYPE_GVCFS: drop variant records with no usable PLs
    no_pl='N_ALT>1 && N_PASS(FMT/PL[:0]!="." & (FMT/DP!=0 | FMT/GQ!=0))==0'
    bcftools view -e "\$no_pl" -Oz -o pl_filtered.g.vcf.gz ${combined_gvcf}
    bcftools index -t pl_filtered.g.vcf.gz
    echo "Dropped \$(bcftools view -H -i "\$no_pl" ${combined_gvcf} | wc -l) record(s) without usable PLs." >&2

    # Given sites as BED (0-based, half-open): POS-1 .. POS+len(REF)-1
    bcftools query -f '%CHROM\\t%POS0\\t%END\\n' ${sites_vcf} > sites.bed

    gatk GenotypeGVCFs \\
        --java-options "-Xmx${(task.memory.toGiga() * 0.85).intValue()}g" \\
        -R ${ref} \\
        -V pl_filtered.g.vcf.gz \\
        ${force_args} \\
        -O raw.vcf.gz

    # HaplotypeCaller also reports what it assembles itself, and GenotypeGVCFs trims given alleles
    # without support. Keep exactly the given alleles (split to biallelic records, as the final
    # output is); everything else goes to a side file.
    bcftools norm -m -any -Oz -o raw.split.vcf.gz raw.vcf.gz
    bcftools index -t raw.split.vcf.gz
    bcftools norm -m -any -Oz -o sites.split.vcf.gz ${sites_vcf}
    bcftools index -t sites.split.vcf.gz

    bcftools isec -c none -n=2 -w1 -Oz -o ${batch_id}.${interval_name}.vcf.gz raw.split.vcf.gz sites.split.vcf.gz
    bcftools isec -c none -C -w1 -Oz -o ${batch_id}.${interval_name}.denovo.vcf.gz raw.split.vcf.gz sites.split.vcf.gz
    bcftools isec -c none -C -w1 -Oz -o ${batch_id}.${interval_name}.missing.vcf.gz sites.split.vcf.gz raw.split.vcf.gz
    bcftools index -t ${batch_id}.${interval_name}.vcf.gz

    n_given=\$(bcftools view -H sites.split.vcf.gz | wc -l)
    n_kept=\$(bcftools view -H ${batch_id}.${interval_name}.vcf.gz | wc -l)
    n_denovo=\$(bcftools view -H ${batch_id}.${interval_name}.denovo.vcf.gz | wc -l)
    echo "Given alleles: \$n_given; genotyped and kept: \$n_kept; not emitted by GATK: \$((n_given - n_kept)); other alleles dropped: \$n_denovo." >&2
    """

    stub:
    """
    touch ${batch_id}.${interval_name}.vcf.gz
    touch ${batch_id}.${interval_name}.vcf.gz.tbi
    touch ${batch_id}.${interval_name}.denovo.vcf.gz
    touch ${batch_id}.${interval_name}.missing.vcf.gz
    """

}


//
