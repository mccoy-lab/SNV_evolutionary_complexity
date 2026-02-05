#!/usr/bin/env python3

"""
TITLE:
    Somatic variant calling for a population of blood clones.

AUTHORS:
    M. Tassia

USAGE: 
    snakemake --configfile config/config.yaml --profile /path/to/profile_dir/ --use-conda -p # slurm
    snakemake --configfile config/config.yaml --profile /path/to/profile_dir/ --use-conda --cores 16 -p # local

DESCRIPTION:
    This pipeline is designed to reanalze CRAM data from the EGAD00001007851 dataset (will be co-opted for other Sanger group HSPC datasets).
    Specifically, given a set of CRAM files, this pipeline will perform variant calling using GATK's germline genotyping pipeline.
"""

#--- LIBRARY IMPORTS ---#
import pathlib
import pandas as pd

#--- CONFIGURATION ---#
# configure shell behavior for all rules
shell.executable("/bin/bash")
shell.prefix("set -euo pipefail;")

#--- FUNCTION VARIABLE DECLARATION ---#
def get_sample_crams(sample_manifest, individual):
    """
    Function will subset sample_manifest (TSV) to only rows where RG_DS == individual.
    For each sample_accession_id in the subset, any line with "True" in the fields "DS_MISMATCH",
    "MULTIPLE_INDIVIDUALS", or "RG_SM_MISMATCH" will be removed. Finally, the function will create
    a dictionary mapping each RG_SM to a list of associated CRAM file_basenames.
    """
    crams_dict = {}
    # Read the sample manifest
    df = pd.read_csv(sample_manifest, sep='\t')

    # Filter manifest for the individual of interest
    individual_samples = df[df['RG_DS'] == individual]

    # Remove samples where DS_MISMATCH, MULTIPLE_INDIVIDUALS, or RG_SM_MISMATCH is True
    # This assumes these columns are boolean or string with "True"/"False"
    individual_samples = individual_samples[
        (individual_samples['DS_MISMATCH'] != True) &
        (individual_samples['MULTIPLE_INDIVIDUALS'] != True) &
        (individual_samples['RG_SM_MISMATCH'] != True)
    ]

    # If no samples are found for the individual, return error
    if individual_samples.empty:
        raise ValueError(f"No samples found for individual '{individual}' in the sample manifest.")

    # Create a dictionary mapping RG_SM to list of CRAM file_names
    crams_dict = individual_samples.groupby('RG_SM')['file_basename'].apply(list).to_dict()
    return crams_dict

def get_scatters(wildcards):
    """
    Get output VCF file paths for all scattered intervals after liftover.

    This function performs the following steps:
    1. Resolves the output directory for intervals using the 'create_intervals' checkpoint and provided wildcards.
    2. Identifies all scatter interval names by searching for matching files in the interval directory.
    3. Constructs the output file paths for the 'liftover_vcfs' rule by expanding the pattern with the scatter names.
    4. Returns a list of file paths for the lifted VCFs corresponding to each scatter interval.

    Args:
        wildcards: Snakemake wildcards object used to parameterize file paths.

    Returns:
        list: File paths for lifted VCFs for each scatter interval.
    """
    interval_dir = checkpoints.create_intervals.get(**wildcards).output[0]
    return expand(outbase + "/liftover/passed/{scatter}.grch38.vcf.gz",
                  scatter=glob_wildcards(os.path.join(interval_dir, "{scatter}-scattered.interval_list")).scatter)

#--- STATIC VARIABLE DECLARATION ---#
chroms = list(range(1,23)) # define autosome list
individual = config["individual"] # individual to process

#--- DYNAMIC VARIABLE DECLARATION ---#
# Read the sample manifest to get the CRAM files for each sample
sample_crams = get_sample_crams(sample_manifest = config["sample_manifest"],
                                individual = individual)
outbase = config["output"]["directory"] + "/" + config["individual"]

#--- RULES ---#
localrules:
    create_intervals,
    create_reference_index

rule index_crams:
    input:
        cram = lambda wildcards: f"{config['input_directory']}/{wildcards.input_file}".replace(" ","")
    output:
        crai = temp(config["output"]["directory"] + "/" + config["individual"] + "/tmp/crai/{input_file}.crai")
    shell:
        """
        samtools index \
            -@ {threads} \
            --output {output.crai} \
            {input.cram}
        """

rule create_reference_index:
# create fasta indices for haplotypecaller if they do not exist
    input:
        ref = config['genome_reference']['grch37']
    output:
        index = config['genome_reference']['grch37'] + ".fai",
        dictionary = config['genome_reference']['grch37'].replace(".fa", ".dict")
    conda:
        "../envs/variant_calling.yaml"
    shell:
        """
        samtools faidx {input.ref}
        gatk CreateSequenceDictionary \
            --java-options "-Xmx{resources.mem_mb}m" \
            -R {input.ref} -O {output.dictionary}
        """

checkpoint create_intervals:
# create genomic intervals for scattering; --dont-mix-contigs means that the 
# --scatter-count flag will specify the minimum number of intervals to create 
# (where each interval does not cross contig boundaries). Thus checkpoint will
# allow for dag to re-evaluate the number of scatters based on the actual 
# number of interval files created.
    input:
        ref = config['genome_reference']['grch37'],
        ref_dict = rules.create_reference_index.output.dictionary
    output:
        intervals = directory(outbase + "/tmp/genomic_intervals/")
    params:
        scatter_count = config["run_params"]["scatter_count"],
        chroms = " ".join(f"-L {c}" for c in chroms)
    log:
        stderr = "logs/create_intervals.log"
    conda:
        "../envs/variant_calling.yaml"
    shell:
        """
        gatk SplitIntervals \
            -R {input.ref} \
            --scatter-count {params.scatter_count} \
            {params.chroms} \
            --dont-mix-contigs \
            -O {output.intervals} 2> {log.stderr}
        """

rule haplotypecaller:
# HaplotypeCaller per scatter per sample
    input:
        crams = lambda wildcards: [
            f"{config['input_directory']}/{cram}".replace(" ", "")
            for cram in sample_crams[wildcards.sample]
        ],
        crais = lambda wildcards: [
            f"{config['output']['directory']}/{config['individual']}/tmp/crai/{pathlib.Path(cram).stem}.cram.crai".replace(" ", "")
            for cram in sample_crams[wildcards.sample]
        ],
        ref = config['genome_reference']['grch37'].replace(" ", ""),
        ref_index = rules.create_reference_index.output.index.replace(" ", ""),
        ref_dict = rules.create_reference_index.output.dictionary.replace(" ", ""),
        interval = lambda wildcards: f"{rules.create_intervals.output.intervals}/{{wildcards.scatter}}-scattered.interval_list".replace(" ","")
    output:
        gVCF = temp(outbase + "/gVCFs/{sample}.{scatter}.g.vcf.gz"),
        index = temp(outbase + "/gVCFs/{sample}.{scatter}.g.vcf.gz.tbi")
    conda:
        "../envs/variant_calling.yaml"
    threads:
        config['run_params']['haplotypecaller']['threads']
    resources:
        mem_mb = config['run_params']['haplotypecaller']['mem_mb'],
        time = "24:00:00"
    shell:
        """
        #* Create input string for merging CRAMs
        for file in {input.crams}; do
            cram_inputs+="--input $file "
        done

        #* Create input string for CRAI files
        for file in {input.crais}; do
            crai_inputs+="--read-index $file "
        done

        echo "processing $cram_inputs..."
        echo "processing $crai_inputs..."

        #* Run HaplotypeCaller
        gatk HaplotypeCaller --java-options "-Xmx{resources.mem_mb}m" \
            --native-pair-hmm-threads {threads} \
            --emit-ref-confidence GVCF \
            --reference {input.ref} \
            --intervals {input.interval} \
            --output {output.gVCF} \
            $cram_inputs \
            $crai_inputs
        """

rule genomicsDBimport:
# Make genomeDB across sample gVCFs
    input:
        gvcfs = expand(outbase + "/gVCFs/{sample}.{{scatter}}.g.vcf.gz",
                        sample = sample_crams.keys()),
        indices = expand(outbase + "/gVCFs/{sample}.{{scatter}}.g.vcf.gz.tbi",
                        sample = sample_crams.keys()),
        interval = lambda wildcards: f"{rules.create_intervals.output.intervals}/{{wildcards.scatter}}-scattered.interval_list".replace(" ","")
    output:
        db = temp(directory(config["output"]["directory"] + "/" + config['individual'] + "/tmp/{scatter}_GenDB")),
        namemap = temp(config["output"]["directory"] + "/" + config['individual'] + "/tmp/{scatter}_GenDB.namemap.txt"),
        tmp_dir = temp(directory(outbase + "/tmp/genDB_tmp_{scatter}"))
    params:
        batch_size = config["run_params"]["genomic_db_batch_size"]
    conda:
        "../envs/variant_calling.yaml"
    threads:
        config['run_params']['genomicDBimport']['threads']
    resources:
        mem_mb = config['run_params']['genomicDBimport']['mem_mb'],
        time = "72:00:00"
    shell:
        """
        # Make tmp directory
        mkdir {output.tmp_dir}

        # Create empty namemap for appending
        touch {output.namemap}

        # Create namemap for GenomicsDBImport
        for file in {input.gvcfs}; do
            name=$(bcftools query --list-samples $file | xargs)
            printf "$name\t$file\n" >> {output.namemap}
        done

        # Import gVCFs into GenomicsDB using namemap
        gatk GenomicsDBImport \
            --java-options "-Xmx{resources.mem_mb}m " \
            --sample-name-map {output.namemap} \
            --genomicsdb-workspace-path {output.db} \
            --intervals {input.interval} \
            --batch-size {params.batch_size} \
            --tmp-dir {output.tmp_dir} \
            --verbosity DEBUG \
            --reader-threads {threads} \
            --genomicsdb-shared-posixfs-optimizations true \
            --bypass-feature-reader \
            --consolidate true \
            --max-num-intervals-to-import-in-parallel 2
        """

rule genotype_gvcfs:
# Using the genomicsDB, genotype samples
    input:
        db = rules.genomicsDBimport.output.db,
        ref = config['genome_reference']['grch37']
    output:
        vcf = temp(outbase + "/genotypes/{scatter}.vcf.gz"),
        index = temp(outbase + "/genotypes/{scatter}.vcf.gz.tbi")
    conda:
        "../envs/variant_calling.yaml"
    threads:
        config['run_params']['genotype_gvcfs']['threads']
    resources:
        mem_mb = config['run_params']['genotype_gvcfs']['mem_mb'],
        time = "48:00:00"
    shell:
        """
        gatk GenotypeGVCFs \
            --java-options "-Xmx{resources.mem_mb}m" \
            -R {input.ref} \
            -V gendb://{input.db} \
            -O {output.vcf}
        """

rule liftover_vcfs:
# Liftover GRCh37 VCF to GRCh38 using bcftools LiftOver
    input:
        vcf = rules.genotype_gvcfs.output.vcf,
        vcf_index = rules.genotype_gvcfs.output.index,
        chain = config['genome_reference']['chain'],
        grch37 = config['genome_reference']['grch37'],
        grch38 = config['genome_reference']['grch38']
    output:
        reject = outbase + "/liftover/failed/{scatter}.reject.vcf.gz",
        lifted = protected(outbase + "/liftover/passed/{scatter}.grch38.vcf.gz"),
        lifted_idx = protected(outbase + "/liftover/passed/{scatter}.grch38.vcf.gz.tbi")
    conda:
        "../envs/liftover.yaml"
    threads:
        config['run_params']['liftover']['threads']
    resources:
        mem_mb = config['run_params']['liftover']['mem_mb'],
        time = "4:00:00"
    shell:
        """
        bcftools +liftover --no-version -Ou {input.vcf} -- \
            -s {input.grch37} \
            -f {input.grch38} \
            -c {input.chain} \
            --reject {output.reject} \
            --reject-type z \
            --write-src |\
        bcftools sort -O z -o {output.lifted}
        bcftools index --tbi {output.lifted}
        """

rule concatonate_vcfs:
# Concatonate lifted VCFs across scatters into single VCF for downstream processing
    input:
        vcfs = get_scatters
    output:
        vcf = outbase + "/" + config["individual"] + ".grch38.vcf.gz",
        input_list = temp(outbase + "/tmp/input.list")
    conda:
        "../envs/variant_calling.yaml"
    threads:
        config['run_params']['concatonate_vcfs']['threads']
    resources:
        mem_mb = config['run_params']['concatonate_vcfs']['mem_mb'],
        time = "24:00:00"
    shell:
        """
        #* Create input list for appending in loop below
        touch {output.input_list}

        #* Append each chromosomal VCF to the input list
        for file in {input.vcfs}; do
            printf "$file\n" >> {output.input_list}
        done

        #* Merge VCFs
        gatk MergeVcfs \
            --java-options "-Xmx{resources.mem_mb}m" \
            -I {output.input_list} \
            -O {output.vcf}
        """

rule split_multiallelic:
# Split all multiallelic records into separate records
    input:
        vcf = rules.concatonate_vcfs.output.vcf
    output:
        vcf = outbase + "/" + config["individual"] + ".grch38.split.vcf.gz",
        index = outbase + "/" + config["individual"] + ".grch38.split.vcf.gz.tbi"
    conda:
        "../envs/variant_calling.yaml"
    threads:
        config['run_params']['concatonate_vcfs']['threads']
    resources:
        mem_mb = config['run_params']['concatonate_vcfs']['mem_mb'],
        time = "24:00:00"
    shell:
        """
        bcftools norm -m -any --threads {threads} -O z -o {output.vcf} {input.vcf}
        bcftools index --tbi --threads {threads} {output.vcf}
        """
