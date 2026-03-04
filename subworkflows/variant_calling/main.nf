// variant_calling subworkflow

nextflow.enable.dsl = 2

include { INDEX_BAM }         from "./modules/index_bam.nf"
include { HAPLOTYPECALLER }   from "./modules/haplotypecaller.nf"
include { GENOMICSDB_IMPORT } from "./modules/genomicsdb_import.nf"
include { GENOTYPE_GVCFS }    from "./modules/genotype_gvcfs.nf"


//


//----------------------------------------------------------------------------//
// variant_calling subworkflow
//----------------------------------------------------------------------------//

workflow variant_calling {

    take:
        input_bam_ch   // val(clone_name), path(bam)               — N elements
        interval_ch    // val(interval_name), path(interval_file)   — S elements
        ref_ch         // value channel: [path(grch37), path(fai), path(dict)]

    main:

        // Index input BAMs
        INDEX_BAM(input_bam_ch)

        // Cartesian product: every clone × every interval → bam_chunks
        bam_chunks = INDEX_BAM.out.indexed_bams
            .combine(interval_ch)
            .map { clone, bam, bai, interval_name, interval ->
                tuple(clone, interval_name, bam, bai, interval)
            }

        // HaplotypeCaller: one gVCF per clone per interval
        HAPLOTYPECALLER(bam_chunks, ref_ch)

        // Group gVCFs by interval, re-join with interval file for GenomicsDB
        grouped_vcfs = HAPLOTYPECALLER.out.vcf_files
            .map { clone, interval, vcf, tbi -> tuple(interval, vcf, tbi) }
            .groupTuple(by: 0)
            .join(interval_ch, by: 0)

        // Build one GenomicsDB per interval (all clones)
        GENOMICSDB_IMPORT(grouped_vcfs)

        // Joint genotyping per interval
        GENOTYPE_GVCFS(GENOMICSDB_IMPORT.out.genomic_db, ref_ch)

    emit:
        multisample_vcf = GENOTYPE_GVCFS.out.multisample_vcf

}


//
