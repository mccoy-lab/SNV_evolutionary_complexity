// site_filter subworkflow

nextflow.enable.dsl = 2

include { VQSR_RECALIBRATE } from "./modules/vqsr_recalibrate.nf"
include { VQSR_APPLY }       from "./modules/vqsr_apply.nf"
include { SITE_FILTER }      from "./modules/site_filter.nf"


//


//----------------------------------------------------------------------------//
// site_filter subworkflow: VQSR on the joint VCF, then drop non-PASS records and records in the site mask
//----------------------------------------------------------------------------//

workflow site_filter {

    take:
        ch_joint     // val(meta), path(joint_vcf), path(tbi)
        ch_bundle    // value channel: VQSR resource files
        ch_mask      // value channel: site mask BED

    main:

        // One SNP and one INDEL model per donor
        ch_recal_in = ch_joint
            .combine(Channel.of('snp', 'indel'))
            .map { meta, vcf, tbi, mode -> tuple(meta, mode, vcf, tbi) }

        VQSR_RECALIBRATE(ch_recal_in, ch_bundle)

        ch_snp   = VQSR_RECALIBRATE.out.recal.filter { it[1] == 'snp'   }.map { meta, mode, recal, idx, tr -> tuple(meta, recal, idx, tr) }
        ch_indel = VQSR_RECALIBRATE.out.recal.filter { it[1] == 'indel' }.map { meta, mode, recal, idx, tr -> tuple(meta, recal, idx, tr) }

        ch_apply_in = ch_joint.join(ch_snp, by: 0).join(ch_indel, by: 0)
        VQSR_APPLY(ch_apply_in)

        SITE_FILTER(VQSR_APPLY.out.vcf, ch_mask)

    emit:
        vcf    = SITE_FILTER.out.vcf      // val(meta), path(vcf), path(tbi)
        ledger = SITE_FILTER.out.ledger   // val(meta), path(ledger)

}


//
