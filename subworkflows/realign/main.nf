// realign subworkflow
//
// Re-aligns input BAMs to params.grch38 reproducing the Sanger canpipe chain
// (bwa mem -T 30 -Y -p | fixmate -m | sort | calmd | samtools markdup).
// Single-pass per BAM: read groups are preserved via samtools fastq -T RG +
// bwa mem -C -H, so multi-lane provenance is kept without per-lane splitting.

nextflow.enable.dsl = 2

include { BWA_INDEX }      from "./modules/bwa_index.nf"
include { BAM2FASTQ }      from "./modules/bam2fastq.nf"
include { BWA }            from "./modules/bwa.nf"
include { MARKDUPLICATES } from "./modules/markduplicates.nf"


//


//----------------------------------------------------------------------------//
// realign subworkflow
//----------------------------------------------------------------------------//

workflow realign {

    take:
        input_bam_ch   // val(clone), path(bam)

    main:

        if (!params.grch38)
            error "params.grch38 must be set for the realign entry"

        BWA_INDEX(Channel.fromPath(params.grch38))

        ref_ch = BWA_INDEX.out.indexed_ref.first()

        BAM2FASTQ(input_bam_ch)

        BWA(BAM2FASTQ.out.fastq, ref_ch)

        MARKDUPLICATES(BWA.out.bam)

    emit:
        bams = MARKDUPLICATES.out.bam

}


//
