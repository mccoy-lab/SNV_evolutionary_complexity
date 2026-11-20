// cna_mask subworkflow

nextflow.enable.dsl = 2

include { ASCAT_ALLELE_COUNTS } from "./modules/ascat_allele_counts.nf"
include { ASCAT_POOLED_NORMAL } from "./modules/ascat_pooled_normal.nf"
include { ASCAT }               from "./modules/ascat.nf"
include { ASCAT_COLLECT }       from "./modules/ascat_collect.nf"
include { ARM_CNA }             from "./modules/arm_cna.nf"
include { CNA_MASK_VCF }        from "./modules/cna_mask_vcf.nf"


//


//----------------------------------------------------------------------------//
// cna_mask subworkflow: ASCAT per clone that passes the coverage filter, arm-level CNA calls, and the VCF with the
// genotypes inside them set to missing
//----------------------------------------------------------------------------//

workflow cna_mask {

    take:
        ch_cov_vcf      // val(meta), path(vcf), path(tbi): coverage-filtered joint VCF
        ch_pass         // val(meta), val(sample): clones that pass the coverage filter
        ch_n_pass       // val(meta), val(n)
        ch_pass_file    // val(meta), path(coverage_pass.txt)
        ch_sorted_bams  // val(meta), val(sample), path(bam), path(bai): clones and ASCAT normals
        ch_ascat_loci   // value channel: masked loci (23 files)
        ch_alleles      // value channel: ASCAT alleles (23 files)
        ch_gc           // value channel
        ch_rt           // value channel
        ch_arms         // value channel: chromosome arms BED

    main:

        // Allele counts of the clones that pass, and of the ASCAT normals (matched mode)
        ch_normal_bams = ch_sorted_bams.filter { meta, s, bam, bai -> s in meta.ascat_normals }
        ch_clone_bams  = ch_sorted_bams.join(ch_pass, by: [0, 1])

        ASCAT_ALLELE_COUNTS(ch_clone_bams.mix(ch_normal_bams), ch_ascat_loci)

        // Counts of the clones
        ch_tumour = ASCAT_ALLELE_COUNTS.out.counts.join(ch_pass, by: [0, 1])

        // Counts of the normal: one normal as it is, several pooled into one
        ch_normal_counts = ASCAT_ALLELE_COUNTS.out.counts.filter { meta, s, counts -> s in meta.ascat_normals }

        ch_single = ch_normal_counts
            .filter { meta, s, counts -> meta.ascat_normals.size() == 1 }
            .map { meta, s, counts -> tuple(meta, counts) }

        ch_to_pool = ch_normal_counts
            .filter { meta, s, counts -> meta.ascat_normals.size() > 1 }
            .map { meta, s, counts -> tuple(groupKey(meta, meta.ascat_normals.size()), s, counts) }
            .groupTuple()
            .map { key, samples, counts -> tuple(key.getGroupTarget(), samples.sort(), counts.flatten()) }

        ASCAT_POOLED_NORMAL(ch_to_pool)

        ch_pooled = ASCAT_POOLED_NORMAL.out.counts.map { meta, name, counts -> tuple(meta, counts) }

        // Unmatched donors have no normal
        ch_none = ch_cov_vcf
            .filter { meta, vcf, tbi -> meta.ascat_mode == 'unmatched' }
            .map { meta, vcf, tbi -> tuple(meta, []) }

        ch_normal = ch_single.mix(ch_pooled).mix(ch_none)

        // ASCAT, one job per clone
        ch_ascat_in = ch_tumour
            .combine(ch_normal, by: 0)
            .map { meta, s, tumour, normal -> tuple(meta, s, tumour, normal) }

        ASCAT(ch_ascat_in, ch_alleles, ch_ascat_loci, ch_gc, ch_rt)

        // Collect the clones of a donor; a donor with no clone left runs the collect with empty inputs
        ch_asc_group = ASCAT.out.ascat
            .combine(ch_n_pass, by: 0)
            .map { meta, s, seg, met, n -> tuple(groupKey(meta, n), seg, met) }
            .groupTuple()
            .map { key, segs, mets -> tuple(key.getGroupTarget(), segs, mets) }

        ch_asc_none = ch_n_pass
            .filter { meta, n -> n == 0 }
            .map { meta, n -> tuple(meta, [], []) }

        ASCAT_COLLECT(ch_pass_file.join(ch_asc_group.mix(ch_asc_none), by: 0))

        // Arm-level and whole-chromosome CNA calls
        ARM_CNA(ASCAT_COLLECT.out.regions.join(ASCAT_COLLECT.out.summary, by: 0), ch_arms)

        // Genotypes inside the calls set to missing
        CNA_MASK_VCF(ch_cov_vcf.join(ARM_CNA.out.mask, by: 0))

    emit:
        vcf     = CNA_MASK_VCF.out.vcf          // val(meta), path(vcf), path(tbi)
        ledger  = CNA_MASK_VCF.out.ledger       // val(meta), path(ledger)
        mask    = ARM_CNA.out.mask              // val(meta), path(arm_cna_mask.bed)
        summary = ASCAT_COLLECT.out.summary     // val(meta), path(ascat_sample_summary.tsv)

}


//
