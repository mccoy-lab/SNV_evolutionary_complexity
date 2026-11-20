// phylo subworkflow

nextflow.enable.dsl = 2

include { CLONALITY_COUNTS }   from "./modules/clonality_counts.nf"
include { CLONALITY }          from "./modules/clonality.nf"
include { RESCUE_SITES }       from "./modules/rescue_sites.nf"
include { PHYLO_INPUT }        from "./modules/phylo_input.nf"
include { SYNTHETIC_GERMLINE } from "./modules/synthetic_germline.nf"
include { SAMPLE_QC }          from "./modules/sample_qc.nf"


//


//----------------------------------------------------------------------------//
// phylo subworkflow: clonality filter, the phylogenetic input (CellPhy / stochastic character mapping), its
// synthetic-germline version and the per-clone QC summary
//----------------------------------------------------------------------------//

workflow phylo {

    take:
        ch_rf_vcf        // val(meta), path(vcf), path(tbi): read-level filter VCF
        ch_cna_vcf       // val(meta), path(vcf), path(tbi): CNA-masked joint VCF
        ch_joint         // val(meta), path(vcf), path(tbi): joint input VCF
        ch_sf_ledger     // val(meta), path(ledger)
        ch_rf_ledger     // val(meta), path(ledger)
        ch_cov_table     // val(meta), path(library_coverage.tsv)
        ch_sensitivity   // val(meta), path(sensitivity.tsv)
        ch_ascat_summary // val(meta), path(ascat_sample_summary.tsv)

    main:

        // Sequoia's binomial mixture model: clones that are not isogenic are removed from the phylogenetic input
        CLONALITY_COUNTS(ch_rf_vcf)
        CLONALITY(CLONALITY_COUNTS.out.counts)

        // Site-wise override alleles of each donor
        RESCUE_SITES(ch_joint.map { meta, vcf, tbi -> meta })

        PHYLO_INPUT(
            ch_rf_vcf
                .join(ch_cna_vcf, by: 0)
                .join(ch_joint, by: 0)
                .join(RESCUE_SITES.out.tsv, by: 0)
                .join(CLONALITY.out.clonal, by: 0)
                .join(CLONALITY.out.table, by: 0)
                .join(ch_sf_ledger, by: 0)
                .join(ch_rf_ledger, by: 0)
        )

        // Rooted version for CellPhy
        SYNTHETIC_GERMLINE(PHYLO_INPUT.out.vcf)

        SAMPLE_QC(
            PHYLO_INPUT.out.vcf
                .join(ch_cov_table, by: 0)
                .join(ch_sensitivity, by: 0)
                .join(ch_ascat_summary, by: 0)
                .join(CLONALITY.out.table, by: 0)
        )

    emit:
        vcf     = PHYLO_INPUT.out.vcf        // val(meta), path(vcf), path(tbi)
        ledger  = PHYLO_INPUT.out.ledger     // val(meta), path(ledger): clonality step
        report  = PHYLO_INPUT.out.report     // val(meta), path(rescue_report.tsv)
        qc      = SAMPLE_QC.out.qc

}


//
