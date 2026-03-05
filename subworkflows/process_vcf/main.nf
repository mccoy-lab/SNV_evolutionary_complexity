// process_vcf subworkflow

nextflow.enable.dsl = 2

include { LIFTOVER_VCFS }      from "./modules/liftover_vcfs.nf"
include { CONCATENATE_VCFS }   from "./modules/concatenate_vcfs.nf"
include { SPLIT_MULTIALLELIC } from "./modules/split_multiallelic.nf"


//


//----------------------------------------------------------------------------//
// process_vcf subworkflow
//----------------------------------------------------------------------------//

workflow process_vcf {

    take:
        multisample_vcf   // val(interval_name), path(vcf), path(tbi)  — S elements

    main:

        // Liftover grch37 --> grch38, if needed
        if (params.aligned_to == 'grch37') {
            LIFTOVER_VCFS(multisample_vcf)
            all_vcfs = LIFTOVER_VCFS.out.lifted_vcf
                .map { interval, reject, lifted, tbi -> tuple(lifted, tbi) }
                .collect()
        }
        else {
            all_vcfs = multisample_vcf
                .map { interval, vcf, tbi -> tuple(vcf, tbi) }
                .collect()
        }

        // Merge all scatter VCFs into a single cohort VCF
        CONCATENATE_VCFS(all_vcfs)

        // Split multiallelic records into biallelic rows
        SPLIT_MULTIALLELIC(CONCATENATE_VCFS.out.merged_vcf)

    emit:
        final_vcf = SPLIT_MULTIALLELIC.out.final_vcf

}


//
