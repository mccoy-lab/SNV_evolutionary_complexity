// force_call subworkflow (pileup counting)

nextflow.enable.dsl = 2

include { PILEUP_COUNTS } from "./modules/pileup_counts.nf"


//


//----------------------------------------------------------------------------//
// force_call subworkflow
//----------------------------------------------------------------------------//

workflow force_call {

    take:
        validated_bam_ch    // val(clone_name), path(bam), path(bai)              — N elements
        interval_sites_ch   // val(interval_name), path(sites), path(tbi)         — intervals with >= 1 site

    main:

        // Every validated clone × every interval with sites
        bam_chunks = validated_bam_ch
            .combine(interval_sites_ch)
            .map { clone, bam, bai, interval_name, sites, tbi ->
                tuple(clone, bam, bai, interval_name, sites, tbi)
            }

        // Pileup counts: one table per clone per interval
        PILEUP_COUNTS(bam_chunks)

    emit:
        counts_ch = PILEUP_COUNTS.out.counts   // val(interval_name), val(clone_name), path(counts)

}


//
