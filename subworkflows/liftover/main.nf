// liftover subworkflow

nextflow.enable.dsl = 2

include { LIFTOVER_VCFS }      from "./modules/liftover_vcfs.nf"
include { CONCATENATE_VCFS }   from "./modules/concatenate_vcfs.nf"
include { SPLIT_MULTIALLELIC } from "./modules/split_multiallelic.nf"


//


//----------------------------------------------------------------------------//
// liftover subworkflow
//----------------------------------------------------------------------------//

workflow liftover {

    take:
        multisample_vcf   // val(interval_name), path(vcf), path(tbi)  — S elements

    main:

        // Static reference channel for liftover (value channel, reused per element)
        liftover_ref_ch = Channel.value(
            tuple(file(params.grch37), file(params.grch38), file(params.chain))
        )

        // Liftover each scatter: GRCh37 → GRCh38
        LIFTOVER_VCFS(multisample_vcf, liftover_ref_ch)

        // Collect all lifted VCFs + indices for merging
        all_lifted = LIFTOVER_VCFS.out.lifted_vcf
            .map { interval, reject, lifted, lifted_tbi -> tuple(lifted, lifted_tbi) }
            .flatten()
            .collect()

        // Merge all scatters into single cohort VCF
        CONCATENATE_VCFS(all_lifted)

        // Split multiallelic records into biallelic rows
        SPLIT_MULTIALLELIC(CONCATENATE_VCFS.out.merged_vcf)

    emit:
        final_vcf = SPLIT_MULTIALLELIC.out.final_vcf

}


//
