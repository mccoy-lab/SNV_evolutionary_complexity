// nf-sanger: works on cluster with -stub.
nextflow.enable.dsl = 2

// Include subworkflows
include { prep_resources }            from "./subworkflows/prep_resources/main"
include { variant_calling }           from "./subworkflows/variant_calling/main"
include { process_vcf }               from "./subworkflows/process_vcf/main"
include { realign as realign_sub }   from "./subworkflows/realign/main"


//


// Help
if (params.help) {

    println """\
    ==========================================================================
    nf-scWGS-pp: Somatic variant calling from clone-based WGS data
    ==========================================================================

    USAGE:
        nextflow run main.nf -params-file <params.json> -profile <profile>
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

    GENOMICSDB OPTIONS:
        --genomicsdb_batch_size    Batch size for GenomicsDBImport (default: ${params.genomicsdb_batch_size})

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
