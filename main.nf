// nf-sanger: works on cluster with -stub.
nextflow.enable.dsl = 2

// Include subworkflows
include { prep_resources }            from "./subworkflows/prep_resources/main"
include { variant_calling }           from "./subworkflows/variant_calling/main"
include { process_vcf }               from "./subworkflows/process_vcf/main"
include { realign as realign_sub }   from "./subworkflows/realign/main"
include { build_sites }              from "./subworkflows/build_sites/main"
include { validate_bams }            from "./subworkflows/validate_bams/main"
include { force_call }               from "./subworkflows/force_call/main"
include { genotype_likelihoods }     from "./subworkflows/genotype_likelihoods/main"
include { gatk_force_call }          from "./subworkflows/gatk_force_call/main"
include { FILTER_GIVEN }             from "./subworkflows/gatk_force_call/modules/filter_given.nf"


//


// Help
if (params.help) {

    println """\
    ==========================================================================
    nf-scWGS-pp: Somatic variant calling from clone-based WGS data
    ==========================================================================

    USAGE:
        nextflow run main.nf -params-file <params.json> -profile <profile>                      # discovery: call + force-call + genotype
        nextflow run main.nf -entry forcecall -params-file <params.json> -profile <profile>     # genotype existing calls (see below)
        nextflow run main.nf -entry realign   -params-file <params.json> -profile <profile>     # re-align BAMs to GRCh38
        nextflow run main.nf -params-file <params.json> -profile <profile> -c config/user.config

    INPUT/OUTPUT OPTIONS:
        --input_folder     Directory containing per-clone .bam files (clone name = filename sans .bam)
        --individual       Donor individual identifier
        --output_folder    Output directory path (REQUIRED)

    REFERENCE GENOME OPTIONS:
        --grch37           Path to GRCh37/hg19 reference FASTA (must have .fai and .dict)
        --grch38           Path to GRCh38/hg38 reference FASTA
        --chain            Path to hg19 -> hg38 liftover chain file

    SCATTER/GATHER OPTIONS:
        --scatter_count    Number of genomic intervals for scattering (default: ${params.scatter_count})

    DISCOVERY BATCHING:
        --batch_size      Clones per batch in the discovery joint-genotyping pass (default: ${params.batch_size})

    FORCECALL ENTRY (-entry forcecall): genotype pre-existing PASS calls in every clone BAM
        --existing_calls         VCF(s) of existing calls (file, glob or directory; one per clone, e.g. '/path/*.flag.vcf.gz')
        --existing_calls_filter  FILTER value(s) to keep (default: ${params.existing_calls_filter})
        --existing_calls_build   grch37 or grch38 (default: aligned_to); grch37 calls on grch38 BAMs are lifted as sites
        --min_callers            Keep sites passing in at least N call sets (default: ${params.min_callers})
        --min_mq / --min_bq      Pileup mapping / base quality thresholds (default: ${params.min_mq} / ${params.min_bq})
        --genotyper              'pileup' (SNVs; pileup counts + own likelihoods) or 'gatk' (HaplotypeCaller --alleles; indels) (default: ${params.genotyper})
        --variant_types          bcftools -v types to genotype, e.g. 'snps' or 'snps,indels' (default: ${params.variant_types})
        --ploidy                 Sample ploidy, genotyper 'pileup' (default: ${params.ploidy})
        --gl_model               Genotype likelihood model, genotyper 'pileup': 'pileup' (per-read) or 'ad' (default: ${params.gl_model})

    EXECUTION PROFILES (choose one):
        -profile docker        Use Docker containers
        -profile singularity   Use Singularity/Apptainer containers
        -profile conda         Use Conda environments
        -profile local         Run locally

    EXAMPLES:

        # Run full pipeline (docker)
        nextflow run main.nf \\
            -params-file params/params_test.json \\
            -profile docker

        # Run on HPC with Slurm + Singularity
        nextflow run main.nf \\
            -params-file params/params_test.json \\
            -profile singularity,slurm \\
            -c config/user.config

    ==========================================================================
    """.stripIndent()
    exit(0)

}

// Version
if (params.version) {
    println "nf-scWGS-pp version: ${workflow.manifest.version}"
    exit(0)
}

// Parameter validation
if (!params.output_folder && !params.help && !params.version) {
    error "Error: --output_folder is required. Use --help for usage information."
}


//


//----------------------------------------------------------------------------//
// nf-scWGS-pp main workflow
//----------------------------------------------------------------------------//

workflow {

    println "\n"
    println "This is nf-scWGS-pp: somatic variant calling from clone-based WGS data."
    println "Usage: nextflow run main.nf -params-file <params.json> -profile <profile>"
    println "\n"

    // Discover clone BAMs from input folder; clone name = filename sans .bam
    input_bam_ch = Channel.fromPath("${params.input_folder}/*.bam")
        .map { bam -> tuple(bam.baseName, bam) }

    // Build reference index, scatter intervals, and verify/fix input BAM sort order
    prep_resources(input_bam_ch)

    // Per-clone, per-interval variant calling → joint genotyping
    variant_calling(
        prep_resources.out.sorted_bam_ch,
        prep_resources.out.interval_ch,
        prep_resources.out.ref_ch
    )

    // Merge scatters + split multiallelic (liftover GRCh37→GRCh38 only if needed)
    process_vcf(variant_calling.out.multisample_vcf)

}


//----------------------------------------------------------------------------//
// forcecall entry — genotype existing PASS calls in every clone BAM
// (PASS sites of params.existing_calls → pileup counts per clone → genotype
// likelihoods). Output: same VCF as the default workflow, no discovery step.
//----------------------------------------------------------------------------//

workflow forcecall {

    println "\n"
    println "nf-scWGS-pp forcecall: force-calling existing PASS calls in every clone BAM."
    println "Usage: nextflow run main.nf -entry forcecall -params-file <params.json> -profile <profile>"
    println "\n"

    if (!params.input_folder)   error "Error: --input_folder is required for the forcecall entry."
    if (!params.existing_calls) error "Error: --existing_calls is required for the forcecall entry."
    if (!params.individual)     error "Error: --individual is required for the forcecall entry."

    // Clone BAMs; clone name = filename prefix before the first '.'
    // e.g. PD37580a_lo0002.sample.dupmarked.bam -> PD37580a_lo0002
    input_bam_ch = Channel.fromPath("${params.input_folder}/*.bam")
        .map { bam -> tuple(bam.name.tokenize('.')[0], bam) }

    // Existing calls: one VCF per clone (a directory is read as <dir>/*.vcf.gz)
    def calls_pattern = new File(params.existing_calls).isDirectory()
        ? "${params.existing_calls}/*.vcf.gz"
        : params.existing_calls
    existing_calls_ch = Channel.fromPath(calls_pattern, checkIfExists: true)
        .map { vcf -> tuple(vcf.name.replaceAll(/\.vcf(\.gz)?$/, ''), vcf) }

    // Genotyping engine
    if (!(params.genotyper in ['pileup', 'gatk']))
        error "Error: --genotyper must be 'pileup' or 'gatk', got '${params.genotyper}'."
    if (params.genotyper == 'pileup' && params.variant_types != 'snps')
        error "Error: genotyper 'pileup' only supports SNVs (--variant_types snps); use --genotyper gatk for indels."

    // Build of the existing calls. Same as the BAMs by default; GRCh37 calls with GRCh38 BAMs are lifted
    // as sites, before genotyping (the genotypes are never lifted)
    def calls_build = params.existing_calls_build ?: params.aligned_to
    def lift_sites  = calls_build != params.aligned_to
    if (lift_sites) {
        if (!(calls_build == 'grch37' && params.aligned_to == 'grch38'))
            error "Error: --existing_calls_build '${calls_build}' with --aligned_to '${params.aligned_to}' is not supported (only grch37 calls on grch38 BAMs)."
        if (!params.grch37 || !params.chain)
            error "Error: lifting the sites of GRCh37 calls needs --grch37 and --chain."
        if (!file("${params.grch37}.fai").exists())
            error "Error: ${params.grch37}.fai not found (samtools faidx)."
    }

    // Reference index, scatter intervals, BAM sort check
    prep_resources(input_bam_ch)

    // Union of PASS alleles of the existing calls (one record per position), split by scatter interval
    ref_ch       = prep_resources.out.ref_ch.map { ref, fai, dict -> tuple(ref, fai) }
    calls_ref_ch = lift_sites ? Channel.value(tuple(file(params.grch37), file("${params.grch37}.fai"))) : ref_ch
    build_sites(existing_calls_ch, prep_resources.out.interval_ch, calls_ref_ch, ref_ch, lift_sites)

    // Index the BAMs and keep those compatible with the reference
    validate_bams(prep_resources.out.sorted_bam_ch, prep_resources.out.ref_ch)

    if (params.genotyper == 'pileup') {

        // Pileup counts for every clone at every site → genotype likelihoods
        force_call(validate_bams.out.validated_bam_ch, build_sites.out.interval_sites_ch)

        genotype_likelihoods(
            force_call.out.counts_ch,
            build_sites.out.interval_sites_ch,
            prep_resources.out.ref_ch
        )
        multisample_vcf = genotype_likelihoods.out.multisample_vcf

    } else {

        // HaplotypeCaller --alleles at the sites → joint genotyping (the force-call pass of the default workflow)
        gatk_force_call(
            validate_bams.out.validated_bam_ch,
            build_sites.out.interval_sites_ch,
            prep_resources.out.interval_ch,
            prep_resources.out.ref_ch
        )
        multisample_vcf = gatk_force_call.out.multisample_vcf

    }

    // Merge scatters + split multiallelic (liftover GRCh37→GRCh38 only if needed)
    process_vcf(multisample_vcf)

    // gatk: the split VCF also has the alleles GATK reports at the given positions; keep the given ones
    if (params.genotyper == 'gatk')
        FILTER_GIVEN(process_vcf.out.final_vcf)

}


//----------------------------------------------------------------------------//
// realign entry — re-align input BAMs to params.grch38
// (BAM2FASTQ → BWA → MARKDUPLICATES). Output: ${params.output_folder}/realigned
//----------------------------------------------------------------------------//

workflow realign {

    println "\n"
    println "nf-scWGS-pp realign: re-aligning input BAMs to params.grch38."
    println "Usage: nextflow run main.nf -entry realign -params-file <params.json> -profile <profile>"
    println "\n"

    // Discover input BAMs; clone name = filename prefix before first '.'
    // e.g. PD40315ac.v1.sample.dupmarked.bam -> PD40315ac
    input_bam_ch = Channel.fromPath("${params.input_folder}/*.bam")
        .map { bam -> tuple(bam.name.tokenize('.')[0], bam) }

    realign_sub(input_bam_ch)

}


//
