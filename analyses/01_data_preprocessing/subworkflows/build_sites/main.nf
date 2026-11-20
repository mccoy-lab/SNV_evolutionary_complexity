// build_sites subworkflow

nextflow.enable.dsl = 2

include { EXTRACT_PASS_SITES } from "./modules/extract_pass_sites.nf"
include { MERGE_SITES }        from "./modules/merge_sites.nf"
include { LIFT_SITES }         from "./modules/lift_sites.nf"
include { SITES_VCF }          from "./modules/sites_vcf.nf"
include { SPLIT_SITES }        from "./modules/split_sites.nf"


//


//----------------------------------------------------------------------------//
// build_sites subworkflow
//----------------------------------------------------------------------------//

workflow build_sites {

    take:
        existing_calls_ch   // val(call_name), path(vcf)               — one per set of existing calls
        interval_ch         // val(interval_name), path(interval_file) — S elements
        calls_ref_ch        // value channel: [path(ref), path(fai)] — reference of the existing calls
        ref_ch              // value channel: [path(ref), path(fai)] — reference of the BAMs
        lift                // true: the calls are in GRCh37 and the BAMs in GRCh38

    main:

        // Unique PASS SNV sites of each set of existing calls
        EXTRACT_PASS_SITES(existing_calls_ch, calls_ref_ch)

        // Union over all call sets, with the number of call sets carrying each site
        MERGE_SITES(EXTRACT_PASS_SITES.out.sites_tsv.collect(), calls_ref_ch)

        // Calls in another build than the BAMs: lift the sites (not the genotypes)
        if (lift) {
            LIFT_SITES(MERGE_SITES.out.sites_tsv, calls_ref_ch, ref_ch)
            sites_tsv = LIFT_SITES.out.sites_tsv
        }
        else {
            sites_tsv = MERGE_SITES.out.sites_tsv
        }

        // One multiallelic record per position
        SITES_VCF(sites_tsv, ref_ch)

        // Sites of each scatter interval (intervals without sites are dropped)
        SPLIT_SITES(interval_ch, SITES_VCF.out.sites_vcf)

    emit:
        interval_sites_ch = SPLIT_SITES.out.interval_sites   // val(interval_name), path(sites), path(tbi)
        sites_vcf         = SITES_VCF.out.sites_vcf

}


//
