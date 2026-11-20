// prep_resources subworkflow

nextflow.enable.dsl = 2

include { DOWNLOAD_1KGP_PON }          from "./modules/downloads.nf"
include { DOWNLOAD_1KGP_STRICT_MASK }  from "./modules/downloads.nf"
include { DOWNLOAD_GATK_BUNDLE }       from "./modules/downloads.nf"
include { DOWNLOAD_ASCAT_REFS }        from "./modules/downloads.nf"
include { DOWNLOAD_CYTOBAND }          from "./modules/downloads.nf"
include { SITE_MASK_BED }              from "./modules/site_mask_bed.nf"
include { COVERAGE_ACCESSIBLE }        from "./modules/coverage_accessible.nf"
include { ASCAT_LOCI }                 from "./modules/ascat_loci.nf"
include { CHROM_ARMS }                 from "./modules/chrom_arms.nf"
include { vqsrFiles }                  from "../common/utils.nf"


//


//----------------------------------------------------------------------------//
// download_resources: the downloads only (entry `resources`, for clusters whose compute nodes have no internet)
//----------------------------------------------------------------------------//

workflow download_resources {

    main:

        DOWNLOAD_1KGP_PON()
        DOWNLOAD_1KGP_STRICT_MASK()
        DOWNLOAD_GATK_BUNDLE(Channel.fromList(vqsrFiles()))
        DOWNLOAD_ASCAT_REFS()
        DOWNLOAD_CYTOBAND()

    emit:
        pon          = DOWNLOAD_1KGP_PON.out.pon                              // [vcf, tbi]
        strict_mask  = DOWNLOAD_1KGP_STRICT_MASK.out.bed
        bundle       = DOWNLOAD_GATK_BUNDLE.out.file.collect()                        // every VQSR resource file
        ascat_loci   = DOWNLOAD_ASCAT_REFS.out.loci
        ascat_alleles = DOWNLOAD_ASCAT_REFS.out.alleles
        ascat_gc     = DOWNLOAD_ASCAT_REFS.out.gc
        ascat_rt     = DOWNLOAD_ASCAT_REFS.out.rt
        cytoband     = DOWNLOAD_CYTOBAND.out.txt

}


//----------------------------------------------------------------------------//
// prep_resources subworkflow: downloads, then everything derived from the reference VCF header and the references
//----------------------------------------------------------------------------//

workflow prep_resources {

    take:
        ch_ref_vcf   // value channel: one donor's joint VCF (contig names and lengths; all donors share the reference)

    main:

        download_resources()

        // Site mask: complement of the strict mask (+ extra BEDs), over the VCF contigs
        extra_beds = Channel.value(params.site_mask_extra_beds.collect { file(it, checkIfExists: true) })
        SITE_MASK_BED(download_resources.out.strict_mask, ch_ref_vcf, extra_beds)

        // Autosomal bases outside the mask (library coverage)
        COVERAGE_ACCESSIBLE(ch_ref_vcf, SITE_MASK_BED.out.bed)

        // ASCAT loci outside the mask
        ASCAT_LOCI(download_resources.out.ascat_loci, SITE_MASK_BED.out.bed)

        // Chromosome arms (arm-level CNA calls)
        CHROM_ARMS(download_resources.out.cytoband)

    emit:
        pon           = download_resources.out.pon            // [vcf, tbi]
        bundle        = download_resources.out.bundle
        site_mask     = SITE_MASK_BED.out.bed
        accessible    = COVERAGE_ACCESSIBLE.out.bed
        ascat_loci    = ASCAT_LOCI.out.loci           // masked loci, 23 files
        ascat_alleles = download_resources.out.ascat_alleles
        ascat_gc      = download_resources.out.ascat_gc
        ascat_rt      = download_resources.out.ascat_rt
        arms          = CHROM_ARMS.out.bed

}


//
