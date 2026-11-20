// coverage subworkflow

nextflow.enable.dsl = 2

include { LIST_CLONES }         from "./modules/list_clones.nf"
include { BAM_SORT_CHECK }      from "./modules/bam_sort_check.nf"
include { LIBRARY_COVERAGE }    from "./modules/library_coverage.nf"
include { COVERAGE_COLLECT }    from "./modules/coverage_collect.nf"
include { COVERAGE_FILTER_VCF } from "./modules/coverage_filter_vcf.nf"
include { bamPath; bamIndex }   from "../common/utils.nf"


//


//----------------------------------------------------------------------------//
// coverage subworkflow: library coverage per clone, and the VCF without failing clones, normals and excluded libraries
//----------------------------------------------------------------------------//

workflow coverage {

    take:
        ch_site_filter   // val(meta), path(vcf), path(tbi)
        ch_accessible    // value channel: BED of the included bases

    main:

        // Clones of each donor (checkpoint of the Snakemake pipeline)
        LIST_CLONES(ch_site_filter)

        ch_clones = LIST_CLONES.out.clones.flatMap { meta, f ->
            f.readLines().findAll { it }.collect { s -> tuple(meta, s) }
        }
        n_clones = LIST_CLONES.out.clones.map { meta, f -> tuple(meta, f.readLines().findAll { it }.size()) }

        // ASCAT normals (matched mode) need a sorted BAM as well
        ch_normals = LIST_CLONES.out.clones.flatMap { meta, f ->
            meta.ascat_normals.collect { s -> tuple(meta, s) }
        }

        // Coordinate-sorted, indexed BAM of every clone and ASCAT normal
        BAM_SORT_CHECK(
            ch_clones.mix(ch_normals).map { meta, s ->
                tuple(meta, s, file(bamPath(meta, s)), bamIndex(meta, s))
            }
        )

        // Coverage of the clones, collected per donor as soon as its last clone is done
        LIBRARY_COVERAGE(
            BAM_SORT_CHECK.out.bam.join(ch_clones, by: [0, 1]),
            ch_accessible
        )

        ch_cov = LIBRARY_COVERAGE.out.coverage
            .combine(n_clones, by: 0)
            .map { meta, s, dist, summary, n -> tuple(groupKey(meta, n), s, dist, summary) }
            .groupTuple()
            .map { key, samples, dists, summaries -> tuple(key.getGroupTarget(), dists, summaries) }

        COVERAGE_COLLECT(LIST_CLONES.out.clones.join(ch_cov, by: 0), ch_accessible)

        // Joint VCF without failing clones, normals and excluded libraries
        COVERAGE_FILTER_VCF(ch_site_filter.join(COVERAGE_COLLECT.out.drop, by: 0))

        // Clones that pass: [meta, sample], and how many each donor has
        ch_pass = COVERAGE_COLLECT.out.passed.flatMap { meta, f ->
            f.readLines().findAll { it }.collect { s -> tuple(meta, s) }
        }
        n_pass = COVERAGE_COLLECT.out.passed.map { meta, f -> tuple(meta, f.readLines().findAll { it }.size()) }

    emit:
        vcf         = COVERAGE_FILTER_VCF.out.vcf          // val(meta), path(vcf), path(tbi)
        ledger      = COVERAGE_FILTER_VCF.out.ledger       // val(meta), path(ledger)
        table       = COVERAGE_COLLECT.out.table           // val(meta), path(library_coverage.tsv)
        pass_clones = ch_pass                              // val(meta), val(sample)
        pass_file   = COVERAGE_COLLECT.out.passed          // val(meta), path(coverage_pass.txt)
        n_pass      = n_pass                               // val(meta), val(n)
        sorted_bams = BAM_SORT_CHECK.out.bam               // val(meta), val(sample), path(bam), path(bai): clones and ASCAT normals

}


//
