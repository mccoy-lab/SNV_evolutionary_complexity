// filter_stats subworkflow

nextflow.enable.dsl = 2

include { FILTER_COUNTS }                 from "./modules/filter_counts.nf"
include { FILTER_COUNTS_PLOT }            from "./modules/filter_counts_plot.nf"
include { ALLELE_FATES_SITE_FILTER }      from "./modules/allele_fates_steps.nf"
include { ALLELE_FATES_COVERAGE_FILTER }  from "./modules/allele_fates_steps.nf"
include { ALLELE_FATES_CNA_MASK }         from "./modules/allele_fates_steps.nf"
include { ALLELE_FATES_SNV_ONLY }         from "./modules/allele_fates_steps.nf"
include { ALLELE_FATES_SNV_FILTER }       from "./modules/allele_fates_steps.nf"
include { ALLELE_FATES_READ_FILTER }      from "./modules/allele_fates_steps.nf"
include { ALLELE_FATES_CLONALITY }        from "./modules/allele_fates_steps.nf"
include { ALLELE_FATES }                  from "./modules/allele_fates.nf"


//


//----------------------------------------------------------------------------//
// filter_stats subworkflow: what each filtering step removes, in counts (with an alluvial plot) and allele by allele
//----------------------------------------------------------------------------//

workflow filter_stats {

    take:
        ch_joint            // val(meta), path(vcf), path(tbi): joint input VCF
        ch_site_mask        // value channel: site mask BED
        ch_sitefilter_vcf   // val(meta), path(vcf), path(tbi)
        ch_cov_vcf          // val(meta), path(vcf), path(tbi)
        ch_cna_vcf          // val(meta), path(vcf), path(tbi)
        ch_sf_vcf           // val(meta), path(vcf), path(tbi): snv_filter VCF
        ch_rf_vcf           // val(meta), path(vcf), path(tbi): read_filter VCF
        ch_phylo_vcf        // val(meta), path(vcf), path(tbi): phylogenetic input
        ch_ledger_site      // val(meta), path(ledger), per step
        ch_ledger_cov
        ch_ledger_cna
        ch_ledger_snv_only
        ch_ledger_pgp
        ch_ledger_sf
        ch_ledger_rf
        ch_ledger_clonality
        ch_rescue_report    // val(meta), path(rescue_report.tsv)

    main:

        // Filter counts: the ledgers of the eight steps of a donor
        ch_tables = ch_ledger_site
            .join(ch_ledger_cov, by: 0)
            .join(ch_ledger_cna, by: 0)
            .join(ch_ledger_snv_only, by: 0)
            .join(ch_ledger_pgp, by: 0)
            .join(ch_ledger_sf, by: 0)
            .join(ch_ledger_rf, by: 0)
            .join(ch_ledger_clonality, by: 0)
            .map { it -> tuple(it[0], it[1..-1]) }

        FILTER_COUNTS(ch_tables)
        FILTER_COUNTS_PLOT(FILTER_COUNTS.out.ledger)

        // Allele fates: one table per step, then all in one
        ALLELE_FATES_SITE_FILTER(ch_joint.join(ch_sitefilter_vcf, by: 0), ch_site_mask)
        ALLELE_FATES_COVERAGE_FILTER(ch_sitefilter_vcf.join(ch_cov_vcf, by: 0))
        ALLELE_FATES_CNA_MASK(ch_cna_vcf)
        ALLELE_FATES_SNV_ONLY(ch_cna_vcf)
        ALLELE_FATES_SNV_FILTER(ch_sf_vcf.join(ch_ledger_sf, by: 0))
        ALLELE_FATES_READ_FILTER(ch_rf_vcf.join(ch_ledger_rf, by: 0))
        ALLELE_FATES_CLONALITY(ch_rf_vcf.join(ch_phylo_vcf, by: 0).join(ch_ledger_clonality, by: 0).join(ch_rescue_report, by: 0))

        ch_fates = ALLELE_FATES_SITE_FILTER.out.tsv
            .join(ALLELE_FATES_COVERAGE_FILTER.out.tsv, by: 0)
            .join(ALLELE_FATES_CNA_MASK.out.tsv, by: 0)
            .join(ALLELE_FATES_SNV_ONLY.out.tsv, by: 0)
            .join(ALLELE_FATES_SNV_FILTER.out.tsv, by: 0)
            .join(ALLELE_FATES_READ_FILTER.out.tsv, by: 0)
            .join(ALLELE_FATES_CLONALITY.out.tsv, by: 0)
            .map { it -> tuple(it[0], it[1..-1]) }

        ALLELE_FATES(ch_fates)

    emit:
        counts = FILTER_COUNTS.out.ledger
        fates  = ALLELE_FATES.out.tsv

}


//
