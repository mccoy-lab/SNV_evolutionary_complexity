// build_sites subworkflow

nextflow.enable.dsl = 2

include { EXTRACT_PASS_SITES } from "./modules/extract_pass_sites.nf"
include { MERGE_SITES }        from "./modules/merge_sites.nf"
include { SPLIT_SITES }        from "./modules/split_sites.nf"


//


//----------------------------------------------------------------------------//
// build_sites subworkflow
//----------------------------------------------------------------------------//

workflow build_sites {

    take:
        existing_calls_ch   // val(call_name), path(vcf)               — one per set of existing calls
        interval_ch         // val(interval_name), path(interval_file) — S elements
        ref_ch              // value channel: [path(ref), path(fai), path(dict)]

    main:

        // Unique PASS SNV sites of each set of existing calls
        EXTRACT_PASS_SITES(existing_calls_ch, ref_ch)

        // Union over all call sets, with the number of call sets carrying each site
        MERGE_SITES(EXTRACT_PASS_SITES.out.sites_tsv.collect(), ref_ch)

        // Sites of each scatter interval (intervals without sites are dropped)
        SPLIT_SITES(interval_ch, MERGE_SITES.out.sites_vcf)

    emit:
        interval_sites_ch = SPLIT_SITES.out.interval_sites   // val(interval_name), path(sites), path(tbi)
        sites_vcf         = MERGE_SITES.out.sites_vcf

}


//
