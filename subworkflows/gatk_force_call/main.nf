// gatk_force_call subworkflow (HaplotypeCaller --alleles → joint genotyping at the given sites)

nextflow.enable.dsl = 2

include { HAPLOTYPECALLER_GGA }                        from "../variant_calling/modules/haplotypecaller_gga.nf"
include { COMBINE_GVCFS as COMBINE_GVCFS_GGA }         from "../variant_calling/modules/combine_gvcfs.nf"
include { GENOTYPE_GVCFS_FORCED }                      from "./modules/genotype_gvcfs_forced.nf"


//


//----------------------------------------------------------------------------//
// gatk_force_call subworkflow: the force-call pass of the default workflow, fed with the sites
// of the existing calls instead of the sites of a discovery pass
//----------------------------------------------------------------------------//

workflow gatk_force_call {

    take:
        validated_bam_ch    // val(clone_name), path(bam), path(bai)              — N elements
        interval_sites_ch   // val(interval_name), path(sites), path(tbi)         — intervals with >= 1 site
        interval_ch         // val(interval_name), path(interval_file)            — S elements
        ref_ch              // value channel: [path(ref), path(fai), path(dict)]

    main:

        // HaplotypeCaller in GGA mode, GVCF output: every validated clone × every interval with sites
        gga_input = validated_bam_ch
            .combine(interval_sites_ch)
            .map { clone, bam, bai, iv, sites, tbi ->
                tuple(clone, iv, bam, bai, sites, tbi)
            }

        HAPLOTYPECALLER_GGA(gga_input, ref_ch)

        // All clones' gVCFs of an interval together; the scatter interval file bounds CombineGVCFs
        gga_gvcfs_by_interval = HAPLOTYPECALLER_GGA.out.gvcf
            .map { _clone, iv, gvcf, tbi -> tuple(iv, gvcf, tbi) }
            .groupTuple(by: 0)
            .combine(interval_ch, by: 0)
            .map { iv, gvcfs, tbis, ivfile -> tuple('gga_all', iv, gvcfs, tbis, ivfile) }

        COMBINE_GVCFS_GGA(gga_gvcfs_by_interval, ref_ch)

        // Joint genotyping, forcing the output of the given sites
        genotype_input = COMBINE_GVCFS_GGA.out.combined_gvcf
            .map { bid, iv, gvcf, tbi -> tuple(iv, bid, gvcf, tbi) }
            .join(interval_sites_ch, by: 0)
            .map { iv, bid, gvcf, tbi, sites, stbi -> tuple(bid, iv, gvcf, tbi, sites, stbi) }

        GENOTYPE_GVCFS_FORCED(genotype_input, ref_ch)

    emit:
        multisample_vcf = GENOTYPE_GVCFS_FORCED.out.multisample_vcf
            .map { _bid, iv, vcf, tbi -> tuple(iv, vcf, tbi) }   // val(interval_name), path(vcf), path(tbi)

}


//
