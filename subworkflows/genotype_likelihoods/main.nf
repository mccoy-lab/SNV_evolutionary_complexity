// genotype_likelihoods subworkflow

nextflow.enable.dsl = 2

include { COMPUTE_GL } from "./modules/compute_gl.nf"


//


//----------------------------------------------------------------------------//
// genotype_likelihoods subworkflow
//----------------------------------------------------------------------------//

workflow genotype_likelihoods {

    take:
        counts_ch           // val(interval_name), val(clone_name), path(counts)  — N × S' elements
        interval_sites_ch   // val(interval_name), path(sites), path(tbi)         — S' elements
        ref_ch              // value channel: [path(ref), path(fai), path(dict)]

    main:

        // All clones' counts of an interval together, joined with the interval's sites
        per_interval = counts_ch
            .groupTuple(by: 0)
            .join(interval_sites_ch, by: 0)
            .map { interval_name, clones, count_files, sites, tbi ->
                tuple(interval_name, sites, tbi, clones, count_files)
            }

        COMPUTE_GL(per_interval, ref_ch)

    emit:
        multisample_vcf = COMPUTE_GL.out.multisample_vcf   // val(interval_name), path(vcf), path(tbi)  — S' elements

}


//
