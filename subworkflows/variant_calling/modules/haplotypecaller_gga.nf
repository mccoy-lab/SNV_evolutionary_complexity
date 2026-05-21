// HAPLOTYPECALLER_GGA module (force-call at union sites, genotype-given-alleles)

nextflow.enable.dsl = 2

//

process HAPLOTYPECALLER_GGA {

    tag "${clone_name}: ${interval_name}"
    label 'gatk'

    input:
    tuple val(clone_name), val(interval_name),
        path(bam), path(bai),
        path(sites_vcf), path(sites_tbi)
    tuple path(ref), path(ref_fai), path(ref_dict)

    output:
    tuple val(clone_name),
        val(interval_name),
        path("${clone_name}.${interval_name}.gga.vcf.gz"),
        path("${clone_name}.${interval_name}.gga.vcf.gz.tbi"), emit: vcf

    script:
    """
    gatk HaplotypeCaller \\
        --java-options "-Xmx${(task.memory.toGiga() * 0.85).intValue()}g" \\
        --native-pair-hmm-threads ${task.cpus} \\
        --reference ${ref} \\
        --input ${bam} \\
        --read-index ${bai} \\
        --alleles ${sites_vcf} \\
        --intervals ${sites_vcf} \\
        --disable-tool-default-annotations \\
        -A DepthPerAlleleBySample \\
        -A DepthPerSampleHC \\
        -A Coverage \\
        -A QualByDepth \\
        -A FisherStrand \\
        -A StrandOddsRatio \\
        -A MappingQualityRankSumTest \\
        -A ReadPosRankSumTest \\
        -A RMSMappingQuality \\
        -A BaseQualityRankSumTest \\
        -A ChromosomeCounts \\
        --output ${clone_name}.${interval_name}.gga.vcf.gz
    """

    stub:
    """
    touch ${clone_name}.${interval_name}.gga.vcf.gz
    touch ${clone_name}.${interval_name}.gga.vcf.gz.tbi
    """

}


//
