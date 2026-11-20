// germline subworkflow

nextflow.enable.dsl = 2

include { PGERMLINEPOLY_INPUT }  from "./modules/pgermlinepoly_input.nf"
include { LIST_CHROMS }          from "./modules/list_chroms.nf"
include { PGERMLINEPOLY_CONFIG } from "./modules/pgermlinepoly_config.nf"
include { PGERMLINEPOLY_CHROM }  from "./modules/pgermlinepoly_chrom.nf"
include { PGERMLINEPOLY_GATHER } from "./modules/pgermlinepoly_gather.nf"
include { gatherInOrder }        from "../common/utils.nf"


//


//----------------------------------------------------------------------------//
// germline subworkflow: SNV-only split of the CNA-masked VCF, scored for germline polymorphism per chromosome
//----------------------------------------------------------------------------//

workflow germline {

    take:
        ch_cna_vcf   // val(meta), path(vcf), path(tbi): CNA-masked joint VCF

    main:

        // One biallelic record per SNV allele
        PGERMLINEPOLY_INPUT(ch_cna_vcf)

        // Chromosomes with records (checkpoint of the Snakemake pipeline): [meta, idx, chrom], idx = VCF order
        LIST_CHROMS(PGERMLINEPOLY_INPUT.out.vcf)

        ch_chroms = LIST_CHROMS.out.chroms.flatMap { meta, f ->
            f.readLines().findAll { it }.withIndex().collect { chrom, i -> tuple(meta, i, chrom) }
        }
        n_chroms = LIST_CHROMS.out.chroms.map { meta, f -> tuple(meta, f.readLines().findAll { it }.size()) }

        PGERMLINEPOLY_CONFIG(PGERMLINEPOLY_INPUT.out.vcf)

        // pGermlinePoly, one job per chromosome
        ch_scatter = ch_chroms
            .combine(PGERMLINEPOLY_INPUT.out.vcf, by: 0)
            .combine(PGERMLINEPOLY_CONFIG.out.yaml, by: 0)

        PGERMLINEPOLY_CHROM(ch_scatter)

        // Gather in VCF order, as soon as the donor's last chromosome is done
        ch_gather = gatherInOrder(PGERMLINEPOLY_CHROM.out.vcf, n_chroms)

        PGERMLINEPOLY_GATHER(ch_gather)

    emit:
        vcf          = PGERMLINEPOLY_GATHER.out.vcf        // val(meta), path(vcf), path(tbi)
        ledger_snv   = PGERMLINEPOLY_INPUT.out.ledger      // val(meta), path(ledger): SNV-only step
        ledger       = PGERMLINEPOLY_GATHER.out.ledger     // val(meta), path(ledger)
        split_snv    = PGERMLINEPOLY_INPUT.out.vcf         // val(meta), path(vcf), path(tbi)
        chroms       = ch_chroms                           // val(meta), val(idx), val(chrom)
        n_chroms     = n_chroms                            // val(meta), val(n)

}


//
