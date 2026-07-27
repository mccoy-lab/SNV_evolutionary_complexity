// prep_resources subworkflow

nextflow.enable.dsl = 2

include { CREATE_REFERENCE_INDEX } from "./modules/create_reference_index.nf"
include { CREATE_INTERVALS }       from "./modules/create_intervals.nf"
include { CHECK_BAM_SORT }         from "./modules/check_bam_sort.nf"


//


//----------------------------------------------------------------------------//
// prep_resources subworkflow
//----------------------------------------------------------------------------//

workflow prep_resources {

    take:
        input_bam_ch   // val(clone_name), path(bam)

    main:

        // Resolve calling reference from aligned_to
        if (!params.aligned_to)
            error "params.aligned_to must be set to either 'grch37' or 'grch38'"

        def calling_ref
        if (params.aligned_to == 'grch37') {
            if (!params.grch37) error "aligned_to='grch37' but params.grch37 is not set"
            calling_ref = params.grch37
        } else if (params.aligned_to == 'grch38') {
            if (!params.grch38) error "aligned_to='grch38' but params.grch38 is not set"
            calling_ref = params.grch38
        } else {
            error "params.aligned_to must be set to either 'grch37' or 'grch38', got: '${params.aligned_to}'"
        }

        // Index calling reference (produces .fai and .dict)
        CREATE_REFERENCE_INDEX(Channel.fromPath(calling_ref))

        // Scatter autosomal + sex chromosomes into N intervals
        CREATE_INTERVALS(
            Channel.fromPath(calling_ref),
            CREATE_REFERENCE_INDEX.out.fai,
            CREATE_REFERENCE_INDEX.out.dict
        )

        // Expand intervals directory into per-scatter channel elements
        interval_ch = CREATE_INTERVALS.out.intervals_dir
            .flatMap { dir ->
                dir.listFiles()
                   .findAll { it.name.endsWith('-scattered.interval_list') }
                   .sort     { a, b -> a.name <=> b.name }
                   .collect  { f ->
                       def name = f.name.replace('-scattered.interval_list', '')
                       tuple(name, f)
                   }
            }

        // Assemble indexed reference as a reusable value channel
        ref_ch = CREATE_REFERENCE_INDEX.out.fai
            .combine(CREATE_REFERENCE_INDEX.out.dict)
            .map { fai, dict -> tuple(file(calling_ref), fai, dict) }
            .first()

        // Verify each input BAM is coordinate-sorted (via the header SO tag);
        // re-sort into a temporary BAM when it isn't, so every downstream
        // step can assume sorted input.
        CHECK_BAM_SORT(input_bam_ch)

    emit:
        interval_ch   = interval_ch
        ref_ch        = ref_ch
        sorted_bam_ch = CHECK_BAM_SORT.out.bam

}


//
