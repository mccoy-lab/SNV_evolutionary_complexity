// nf-scWGS-filter
nextflow.enable.dsl = 2

// Include subworkflows
include { validateParameters }                    from 'plugin/nf-schema'
include { createDonorChannel }                    from "./subworkflows/common/utils"
include { prep_resources; download_resources }    from "./subworkflows/prep_resources/main"
include { site_filter }                           from "./subworkflows/site_filter/main"
include { coverage }                              from "./subworkflows/coverage/main"
include { cna_mask }                              from "./subworkflows/cna_mask/main"
include { germline }                              from "./subworkflows/germline/main"
include { snv_filter }                            from "./subworkflows/snv_filter/main"
include { phylo }                                 from "./subworkflows/phylo/main"
include { filter_stats }                          from "./subworkflows/filter_stats/main"


//


// Help
if (params.help) {

    println """\
    ==========================================================================
    nf-scWGS-filter: Somatic SNV filtering of joint-genotyped clone-based WGS data
    ==========================================================================

    USAGE:
        nextflow run main.nf -params-file <params.json> -profile <profile>
        nextflow run main.nf -entry resources -params-file <params.json> -profile <profile>   # downloads only
        nextflow run main.nf -params-file <params.json> -profile <profile> -c config/user_slurm.config

    INPUT/OUTPUT OPTIONS:
        --manifest         CSV, one row per donor: dataset, donor, vcf_dir, bam_dir, sex, [age, normals,
                           exclude_libraries, ascat_mode, ascat_normal] (REQUIRED)
        --vcf_joint        Template of the joint VCF of a donor (default: ${params.vcf_joint})
        --bam_folder       Template of the folder searched for the BAM of each library (default: ${params.bam_folder})
        --output_folder    Output directory path (REQUIRED)
        --rescue_sites     Optional TSV (donor, chrom, pos, ref, alt) of SNVs added to the phylogenetic input
        --resources_dir    Where resources are downloaded to, or already are (default: ${params.resources_dir})

    FILTER OPTIONS (see nextflow.config for all, and their defaults):
        --coverage_min_median_depth   Minimum median depth of a clone (default: ${params.coverage_min_median_depth})
        --ascat_*                     ASCAT settings (--ascat_mode matched|unmatched)
        --cna_mask_*                  Arm-level CNA mask
        --pgermlinepoly_*             pGermlinePoly settings
        --snv_filter_*                Site-wise SNV filter thresholds
        --read_filter_*               Read-level filter thresholds (null turns a flag off)
        --clonality_*                 Clonality filter

    EXECUTION PROFILES (choose one):
        -profile docker        Use Docker containers
        -profile singularity   Use Singularity/Apptainer containers
        -profile conda         Use Conda environments (built from envs/*.yaml)
        -profile local         Run locally

    EXAMPLES:

        # Download the resources on the login node, then run
        nextflow run main.nf -entry resources -params-file params/params.json -profile conda
        nextflow run main.nf -params-file params/params.json -profile conda,slurm -c config/user_slurm.config

    ==========================================================================
    """.stripIndent()
    exit(0)

}

// Version
if (params.version) {
    println "nf-scWGS-filter version: ${workflow.manifest.version}"
    exit(0)
}

// Parameter validation (nextflow_schema.json)
if (!params.help && !params.version) {
    validateParameters()
    if (!params.output_folder) error "Error: --output_folder is required. Use --help for usage information."
}


//


//----------------------------------------------------------------------------//
// resources entry — download the resources only (login node with internet access)
//----------------------------------------------------------------------------//

workflow resources {

    println "\n"
    println "nf-scWGS-filter resources: downloading the resources to ${params.resources_dir}."
    println "\n"

    download_resources()

}


//----------------------------------------------------------------------------//
// nf-scWGS-filter main workflow
//----------------------------------------------------------------------------//

workflow {

    println "\n"
    println "This is nf-scWGS-filter: somatic SNV filtering of clone-based WGS data."
    println "Usage: nextflow run main.nf -params-file <params.json> -profile <profile>"
    println "\n"

    // One row of the manifest per donor: [meta, joint VCF, index]
    ch_donor = createDonorChannel()

    // Resources: downloads, site mask, accessible bases, ASCAT loci, chromosome arms
    prep_resources(ch_donor.map { meta, vcf, tbi -> vcf }.first())

    // VQSR (if enabled), then drop non-PASS records and records in the site mask
    site_filter(ch_donor, prep_resources.out.bundle, prep_resources.out.site_mask)

    // Library coverage; remove failing clones, normals and excluded libraries
    coverage(site_filter.out.vcf, prep_resources.out.accessible)

    // ASCAT per clone, arm-level CNA mask
    cna_mask(
        coverage.out.vcf,
        coverage.out.pass_clones,
        coverage.out.n_pass,
        coverage.out.pass_file,
        coverage.out.sorted_bams,
        prep_resources.out.ascat_loci,
        prep_resources.out.ascat_alleles,
        prep_resources.out.ascat_gc,
        prep_resources.out.ascat_rt,
        prep_resources.out.arms
    )

    // SNV-only split, pGermlinePoly per chromosome
    germline(cna_mask.out.vcf)

    // BAMs and indexes of the clones that pass the coverage filter, per donor (read-level filter)
    ch_pass_bams = coverage.out.sorted_bams
        .join(coverage.out.pass_clones, by: [0, 1])
        .combine(coverage.out.n_pass, by: 0)
        .map { meta, s, bam, bai, n -> tuple(groupKey(meta, n), s, bam, bai) }
        .groupTuple()
        .map { key, samples, bams, bais -> tuple(key.getGroupTarget(), samples, bams, bais) }

    // Site-wise SNV filter, then read-level filter
    snv_filter(
        germline.out.vcf,
        germline.out.chroms,
        germline.out.n_chroms,
        prep_resources.out.pon,
        cna_mask.out.mask,
        ch_pass_bams
    )

    // Clonality, phylogenetic input, synthetic germline, per-clone QC
    phylo(
        snv_filter.out.rf_vcf,
        cna_mask.out.vcf,
        ch_donor,
        snv_filter.out.sf_ledger,
        snv_filter.out.rf_ledger,
        coverage.out.table,
        snv_filter.out.sensitivity,
        cna_mask.out.summary
    )

    // What each step removed, per donor and across donors
    filter_stats(
        ch_donor,
        prep_resources.out.site_mask,
        site_filter.out.vcf,
        coverage.out.vcf,
        cna_mask.out.vcf,
        snv_filter.out.sf_vcf,
        snv_filter.out.rf_vcf,
        phylo.out.vcf,
        site_filter.out.ledger,
        coverage.out.ledger,
        cna_mask.out.ledger,
        germline.out.ledger_snv,
        germline.out.ledger,
        snv_filter.out.sf_ledger,
        snv_filter.out.rf_ledger,
        phylo.out.ledger,
        phylo.out.report,
        snv_filter.out.sf_summary,
        snv_filter.out.rf_summary,
        snv_filter.out.rf_settings,
        phylo.out.qc
    )

}


//
