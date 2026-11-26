// snv_filter subworkflow

nextflow.enable.dsl = 2

include { SNV_FILTER_STATS }  from "./modules/snv_filter_stats.nf"
include { SNV_FILTER }        from "./modules/snv_filter.nf"
include { SNV_FILTER_PLOT }   from "./modules/snv_filter_plot.nf"
include { READ_METRICS }      from "./modules/read_metrics.nf"
include { READ_FILTER }       from "./modules/read_filter.nf"
include { READ_FILTER_PLOT }  from "./modules/read_filter_plot.nf"
include { gatherInOrder }     from "../common/utils.nf"


//


//----------------------------------------------------------------------------//
// snv_filter subworkflow: site-wise SNV filter (scatter by chromosome, gather by donor), then the read-level filter
// of the PASS alleles
//----------------------------------------------------------------------------//

workflow snv_filter {

    take:
        ch_pgp_vcf     // val(meta), path(vcf), path(tbi): pGermlinePoly-scored SNVs
        ch_chroms      // val(meta), val(idx), val(chrom)
        ch_n_chroms    // val(meta), val(n)
        ch_pon         // value channel: [vcf, tbi] of the panel of normals
        ch_cna_mask    // val(meta), path(arm_cna_mask.bed)
        ch_pass_bams   // val(meta), val(samples), path(bams), path(bais): the clones that pass the coverage filter

    main:

        // Scatter: statistics per chromosome
        SNV_FILTER_STATS(
            ch_chroms.combine(ch_pgp_vcf, by: 0).combine(ch_cna_mask, by: 0),
            ch_pon
        )

        // Gather: BH over the donor's sites, flags and the soft-masked VCF
        SNV_FILTER(
            gatherInOrder(SNV_FILTER_STATS.out.stats, ch_n_chroms).join(ch_pgp_vcf, by: 0),
            ch_pon
        )

        SNV_FILTER_PLOT(SNV_FILTER.out.sites)

        // Read-level filter of the PASS alleles: metrics per chromosome from the BAMs of the clones
        READ_METRICS(
            ch_chroms
                .combine(SNV_FILTER.out.vcf, by: 0)
                .combine(ch_pass_bams, by: 0)
        )

        READ_FILTER(
            SNV_FILTER.out.vcf
                .join(gatherInOrder(READ_METRICS.out.metrics, ch_n_chroms), by: 0)
                .join(SNV_FILTER.out.ledger, by: 0)
        )

        READ_FILTER_PLOT(READ_FILTER.out.stats.join(READ_FILTER.out.settings, by: 0))

    emit:
        sf_vcf          = SNV_FILTER.out.vcf              // val(meta), path(vcf), path(tbi)
        sf_ledger       = SNV_FILTER.out.ledger           // val(meta), path(ledger)
        sensitivity     = SNV_FILTER.out.sensitivity      // val(meta), path(sensitivity.tsv)
        rf_vcf          = READ_FILTER.out.vcf             // val(meta), path(vcf), path(tbi)
        rf_ledger       = READ_FILTER.out.ledger          // val(meta), path(ledger)
        sf_summary      = SNV_FILTER.out.summary          // val(meta), path(snv_filter_summary.tsv)
        rf_summary      = READ_FILTER.out.summary         // val(meta), path(read_filter_summary.tsv)
        rf_settings     = READ_FILTER.out.settings        // val(meta), path(read_filter_settings.json)

}


//
