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
    This pipeline is designed to reanalze data from the EGAD00001007851 dataset (will be co-opted for other Sanger group HSPC datasets).
    Specifically, given a set of CRAM files, this pipeline will variant call them using GATK HaplotypeCaller and produce a VCF file with annotated variants,
    then the VCF output that is referenced to GRCh37 will be lifted over to GRCh38 using Picard's LiftoverVcf tool.
    
    The output will be piplined to a subsequent snakemake workflow that will perform additional analyses (somatic variant filtering, phylogenetic prep, and SCM).
"""

#--- LIBRARY IMPORTS ---#
import pathlib
import pandas as pd

#--- CONFIGURATION ---#
# configure shell behavior for all rules
shell.executable("/bin/bash")
shell.prefix("set -euo pipefail;")

#--- FUNCTION VARIABLE DECLARATION ---#
def get_sample_crams(sample_manifest, sample_map, individual):
    """
    Function will subset sample_map (TSV) to only rows where individual_id == individual.
    For each sample_accession_id in the subset, it will create a dictionary mapping each
    sample_accession_id to a list of associated CRAM file_names.
    """
    # Read the sample manifest and sample map files
    df = pd.read_csv(sample_manifest, sep='\t')
    sample_map_df = pd.read_csv(sample_map, sep='\t')

    # Filter sample_map for the individual of interest
    individual_samples = sample_map_df[sample_map_df['individual_id'] == individual]
    
    # Merge with the sample manifest to get CRAM file names
    merged_df = pd.merge(individual_samples, df, on='sample_accession_id', how='left')

    # Check if any sample_accession_id in individual_samples is still present in other_samples
    # If present, raise warning and remove that sample_accession_id from merged_df
    other_samples = sample_map_df[sample_map_df['individual_id'] != individual]
    for sample_id in individual_samples['sample_accession_id']:
        if sample_id in other_samples['sample_accession_id'].values:
            print(f"WARNING: Sample <{sample_id}> is present in multiple individuals. Skipping...")
            merged_df = merged_df[merged_df['sample_accession_id'] != sample_id]

    # Print debug information
    # print(f"DEBUG: Merged DataFrame for individual '{individual}':\n{merged_df}")
    # print(f"DEBUG: Unique individual_id: {individual_samples['individual_id'].unique()}")
    # print(f"DEBUG: Unique study_accession_id: {individual_samples['study_accession_id'].unique()}")

    # Create a dictionary mapping sample_accession_id to list of CRAM file_names
    crams_dict = merged_df.groupby('sample_accession_id')['file_name'].apply(list).to_dict()
    return crams_dict

#--- STATIC VARIABLE DECLARATION ---#
chroms = list(range(1,23)) # define autosome list
individual = config["individual"] # individual to process

#--- DYNAMIC VARIABLE DECLARATION ---#
# Read the sample manifest to get the CRAM files for each sample
sample_crams = get_sample_crams(sample_manifest = config["sample_manifest"],
                                sample_map = config["sample_map"],
                                individual = individual)

#--- RULES ---#
localrules:
    create_intervals,
    create_namemap

rule index_crams:
    input:
        cram = lambda wildcards: [
            f"{config['input_directory']}/{cram}".replace(" ","")
            for cram in sample_crams[wildcards.sample]
        ]
    output:
        crai = temp(config["output"]["directory"] + "/crai/{sample}.cram.crai")
    shell:
        """
        samtools index \
            -@ {threads} \
            --output {output.crai} \
            {input.cram}
        """

rule create_reference_index:
# create fasta indices for haplotype caller if they do not exist
    input:
        ref = config['genome_reference']['grch37']
    output:
        index = config['genome_reference']['grch37'] + ".fai",
        dictionary = config['genome_reference']['grch37'].replace(".fa", ".dict")
    conda:
        "../envs/analysis_env.yaml"
    resources:
        mem_mb = config['run_params']['gatk']['mem_mb'],
        time = "2:00:00"
    shell:
        """
        samtools faidx {input.ref}
        gatk CreateSequenceDictionary \
            --java-options "-Xmx{resources.mem_mb}m" \
            -R {input.ref} -O {output.dictionary}
        """

rule create_intervals:
    input:
        ref = config['genome_reference']['grch37']
    output:
        intervals = temp(expand(config["output"]["directory"] + "/" + config["individual"] + "/tmp/genomic_intervals/{scatter}-scattered.interval_list",
                            scatter = ["{0:0{width}d}".format(i, width = len(str(config['run_params']['scatter_count'])) + 1) 
                                for i in range(config['run_params']['scatter_count'])]))
    params:
        scatter_count = config["run_params"]["scatter_count"],
        chroms = " ".join(f"-L {c}" for c in chroms),
        out_dir = config["output"]["directory"] + "/" + config["individual"] + "/tmp/genomic_intervals/"
    log:
        stderr = "logs/create_intervals.log"
    conda:
        "../envs/analysis_env.yaml"
    shell:
        """
        gatk SplitIntervals \
            -R {input.ref} \
            --scatter-count {params.scatter_count} \
            {params.chroms} \
            -O {params.out_dir} 2> {log.stderr}
        """

rule haplotypecaller:
# HaplotypeCaller per scatter per sample
    input:
        crams = lambda wildcards: [
            f"{config['input_directory']}/{cram}".replace(" ","")
            for cram in sample_crams[wildcards.sample]
        ],
        crais = lambda wildcards: [
            f"{config['output']['directory']}/crai/{pathlib.Path(cram).stem}.cram.crai".replace(" ","")
            for cram in sample_crams[wildcards.sample]
        ],
        ref = config['genome_reference']['grch37'],
        ref_index = rules.create_reference_index.output.index,
        ref_dict = rules.create_reference_index.output.dictionary,
        interval = config["output"]["directory"] + "/" + config["individual"] + "/tmp/genomic_intervals/{scatter}-scattered.interval_list"
    output:
        gVCF = config["output"]["directory"] + "/" + config["individual"] + "/gVCFs/{sample}.{scatter}.g.vcf.gz",
        index = config["output"]["directory"] + "/" + config["individual"] + "/gVCFs/{sample}.{scatter}.g.vcf.gz.tbi",
    conda:
        "../envs/analysis_env.yaml"
    threads:
        config['run_params']['gatk']['threads']
    resources:
        mem_mb = config['run_params']['gatk']['mem_mb'],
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

rule create_namemap:
    input:
        gvcfs = expand(config["output"]["directory"] + "/" + config["individual"] + "/gVCFs/{sample}.{{scatter}}.g.vcf.gz",
                        sample = sample_crams.keys()),
        indices = expand(config["output"]["directory"] + "/" + config["individual"] + "/gVCFs/{sample}.{{scatter}}.g.vcf.gz.tbi",
                        sample = sample_crams.keys())
    output:
        namemap = temp(config["output"]["directory"] + "/" + config['individual'] + "/tmp/{scatter}_GenDB.namemap.txt")
    conda:
        "../envs/analysis_env.yaml"
    shell:
        """
        #* Create empty namemap for appending
        touch {output.namemap}

        #* Create namemap for GenomicsDBImport
        for file in {input.gvcfs}; do
            name=$(bcftools query --list-samples $file | xargs)
            printf "$name\t$file\n" >> {output.namemap}
        done
        """

rule genomicDBimport:
# Make genomeDB across sample gVCFs
    input:
        gvcfs = expand(config["output"]["directory"] + "/" + config["individual"] + "/gVCFs/{sample}.{{scatter}}.g.vcf.gz",
                        sample = sample_crams.keys()),
        indices = expand(config["output"]["directory"] + "/" + config["individual"] + "/gVCFs/{sample}.{{scatter}}.g.vcf.gz.tbi",
                        sample = sample_crams.keys()),
        namemap = rules.create_namemap.output.namemap,
        interval = config["output"]["directory"] + "/" + config["individual"] + "/tmp/genomic_intervals/{scatter}-scattered.interval_list"
    output:
        db = temp(directory(config["output"]["directory"] + "/" + config['individual'] + "/tmp/{scatter}_GenDB"))
    params:
        batch_size = config["run_params"]["genomic_db_batch_size"],
        tmp_dir = config["output"]["directory"] + "/tmp"
    conda:
        "../envs/analysis_env.yaml"
    threads:
        config['run_params']['gatk']['threads']
    resources:
        mem_mb = config['run_params']['gatk']['mem_mb'],
        time = "72:00:00"
    shell:
        """
        #* Import gVCFs into GenomicsDB using namemap
        gatk GenomicsDBImport \
            --java-options "-Xmx{resources.mem_mb}m" \
            --sample-name-map {input.namemap} \
            --genomicsdb-workspace-path {output.db} \
            --intervals {input.interval} \
            --batch-size {params.batch_size} \
            --tmp-dir {params.tmp_dir} \
            --verbosity DEBUG \
            --reader-threads {threads}
        """

rule genotype_gvcfs:
# Using the genomicsDB, genotype samples
    input:
        db = rules.genomicDBimport.output.db,
        ref = config['genome_reference']['grch37']
    output:
        vcf = config["output"]["directory"] + "/" + config["individual"] + "/genotypes/{scatter}.vcf.gz",
        index = config["output"]["directory"] + "/" + config["individual"] + "/genotypes/{scatter}.vcf.gz.tbi"
    conda:
        "../envs/analysis_env.yaml"
    threads:
        config['run_params']['gatk']['threads']
    resources:
        mem_mb = config['run_params']['gatk']['mem_mb'],
        time = "48:00:00"
    shell:
        """
        gatk GenotypeGVCFs \
            --java-options "-Xmx{resources.mem_mb}m" \
            -R {input.ref} \
            -V gendb://{input.db} \
            -O {output.vcf}
        """