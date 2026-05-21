// variant_calling subworkflow

nextflow.enable.dsl = 2

include { INDEX_BAM }             from "./modules/index_bam.nf"
include { CHECK_RESOURCES }       from "./modules/check_resources.nf"
include { HAPLOTYPECALLER }       from "./modules/haplotypecaller.nf"
include { COMBINE_GVCFS }         from "./modules/combine_gvcfs.nf"
include { GENOTYPE_GVCFS }        from "./modules/genotype_gvcfs.nf"
include { UNION_SITES }           from "./modules/union_sites.nf"
include { HAPLOTYPECALLER_GGA }   from "./modules/haplotypecaller_gga.nf"
include { MERGE_BATCHES }         from "./modules/merge_batches.nf"


//


//----------------------------------------------------------------------------//
// variant_calling subworkflow
//----------------------------------------------------------------------------//

workflow variant_calling {

    take:
        input_bam_ch   // val(clone_name), path(bam)               — N elements
        interval_ch    // val(interval_name), path(interval_file)   — S elements
        ref_ch         // value channel: [path(ref), path(fai), path(dict)]

    main:

        // Index input BAMs
        INDEX_BAM(input_bam_ch)

        // Check BAM/reference compatibility: one job per clone — exits 1 if incompatible
        CHECK_RESOURCES(
            INDEX_BAM.out.indexed_bams.map { clone, bam, bai -> tuple(clone, bam) },
            ref_ch.map { ref, fai, dict -> dict }
        )

        // Validated clones — drop those whose BAM is incompatible with the reference
        validated_clones = INDEX_BAM.out.indexed_bams
            .join(CHECK_RESOURCES.out.validation_status, by: 0)
            .filter { _c, _b, _i, v -> v == 'validated' }
            .map { c, b, i, _v -> tuple(c, b, i) }

        // Sequential auto-batching: sort by clone name, chunk into batches of params.batch_size
        batched_clones = validated_clones
            .toSortedList { a, b -> a[0] <=> b[0] }
            .flatMap { list ->
                list.collate(params.batch_size).withIndex().collect { chunk, idx ->
                    tuple(String.format('batch%03d', idx), chunk)
                }
            }

        // Flat (clone, batch_id) lookup for joining HC outputs
        clone_to_batch = batched_clones
            .flatMap { bid, chunk -> chunk.collect { tuple(it[0], bid) } }

        // Cartesian product: every validated clone × every interval → bam_chunks
        bam_chunks = validated_clones
            .combine(interval_ch)
            .map { clone, bam, bai, interval_name, interval ->
                tuple(clone, interval_name, bam, bai, interval)
            }

        // HaplotypeCaller: one gVCF per clone per interval
        HAPLOTYPECALLER(bam_chunks, ref_ch)

        // Attach batch_id to each HC output; group by (batch, interval); attach interval file
        grouped_batch_vcfs = HAPLOTYPECALLER.out.vcf_files
            .combine(clone_to_batch, by: 0)
            .map { _clone, iv, vcf, tbi, bid -> tuple(bid, iv, vcf, tbi) }
            .groupTuple(by: [0, 1])
            .map { bid, iv, vcfs, tbis -> tuple(iv, bid, vcfs, tbis) }
            .combine(interval_ch, by: 0)
            .map { iv, bid, vcfs, tbis, ivfile -> tuple(bid, iv, vcfs, tbis, ivfile) }

        // Combine per-batch gVCFs into a single combined gVCF per (batch, interval)
        COMBINE_GVCFS(grouped_batch_vcfs, ref_ch)

        // First-pass joint genotyping (discovery) per (batch, interval)
        GENOTYPE_GVCFS(COMBINE_GVCFS.out.combined_gvcf, ref_ch)

        // Union of sites across batches per interval
        sites_input = GENOTYPE_GVCFS.out.multisample_vcf
            .map { _bid, iv, vcf, tbi -> tuple(iv, vcf, tbi) }
            .groupTuple(by: 0)

        UNION_SITES(sites_input)

        // Force-call pass: per-sample HaplotypeCaller in GGA mode at union sites.
        // No GVCF/DB join across samples — every clone is independent, and every
        // union ALT is genotyped against the clone's reads (AD/PL emitted even
        // with zero support).
        gga_input = validated_clones
            .combine(UNION_SITES.out.sites_vcf)
            .map { clone, bam, bai, iv, sites, stbi ->
                tuple(clone, iv, bam, bai, sites, stbi)
            }

        HAPLOTYPECALLER_GGA(gga_input, ref_ch)

        // Cross-sample merge per interval — every per-sample VCF already covers
        // the full union allele set, so the merge is lossless.
        merge_input = HAPLOTYPECALLER_GGA.out.vcf
            .map { _clone, iv, vcf, tbi -> tuple(iv, vcf, tbi) }
            .groupTuple(by: 0)

        MERGE_BATCHES(merge_input)

    emit:
        multisample_vcf = MERGE_BATCHES.out.merged_vcf

}


//
