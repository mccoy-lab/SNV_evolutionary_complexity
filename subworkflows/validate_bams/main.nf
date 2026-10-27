// validate_bams subworkflow

nextflow.enable.dsl = 2

include { INDEX_BAM }       from "../variant_calling/modules/index_bam.nf"
include { CHECK_RESOURCES } from "../variant_calling/modules/check_resources.nf"


//


//----------------------------------------------------------------------------//
// validate_bams subworkflow: index each BAM and keep those whose contigs match the reference
//----------------------------------------------------------------------------//

workflow validate_bams {

    take:
        input_bam_ch   // val(clone_name), path(bam)                         — N elements
        ref_ch         // value channel: [path(ref), path(fai), path(dict)]

    main:

        // Index input BAMs
        INDEX_BAM(input_bam_ch)

        // Check BAM/reference compatibility: one job per clone
        CHECK_RESOURCES(
            INDEX_BAM.out.indexed_bams.map { clone, bam, bai -> tuple(clone, bam) },
            ref_ch.map { ref, fai, dict -> dict }
        )

        // Validated clones — drop those whose BAM is incompatible with the reference
        validated = INDEX_BAM.out.indexed_bams
            .join(CHECK_RESOURCES.out.validation_status, by: 0)
            .filter { _c, _b, _i, v -> v == 'validated' }
            .map { c, b, i, _v -> tuple(c, b, i) }

    emit:
        validated_bam_ch = validated   // val(clone_name), path(bam), path(bai)

}


//
