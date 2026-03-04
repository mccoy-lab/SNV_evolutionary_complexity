// prep_resources subworkflow

nextflow.enable.dsl = 2

include { CREATE_REFERENCE_INDEX } from "./modules/create_reference_index.nf"
include { CREATE_INTERVALS }       from "./modules/create_intervals.nf"


//


//----------------------------------------------------------------------------//
// prep_resources subworkflow
//----------------------------------------------------------------------------//

workflow prep_resources {

    main:

        // Index GRCh37 reference (produces .fai and .dict)
        CREATE_REFERENCE_INDEX(Channel.fromPath(params.grch37))

        // Scatter autosomal genome into N intervals
        CREATE_INTERVALS(
            Channel.fromPath(params.grch37),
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
            .map { fai, dict -> tuple(file(params.grch37), fai, dict) }
            .first()

    emit:
        interval_ch = interval_ch
        ref_ch      = ref_ch

}


//
