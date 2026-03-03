#!/usr/bin/env python3

"""
TITLE:
    Somatic variant calling for a population of blood clones.

AUTHORS:
    M. Tassia

USAGE: 
    snakemake --configfile config/config.yaml --profile /path/to/profile_dir/ --use-conda -p # slurm
    snakemake --configfile config/config.yaml --use-conda --cores 16 -p # local

DESCRIPTION:
    This pipeline will call all variants from a population of clone-based sequence data. The expected input organization is
    defined by the config['input_directory'] path which should specify a directory of all samples belonging to a single donor.
    Each clone's sequencing library should be captured by a single bam file (e.g., clone1.bam).
"""

#--- LIBRARY IMPORTS ---#
import pathlib
import pandas as pd

#--- CONFIGURATION ---#
# configure shell behavior for all rules
shell.executable("/bin/bash")
shell.prefix("set -euo pipefail;")

#--- FUNCTION VARIABLE DECLARATION ---#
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
                  scatter = glob_wildcards(os.path.join(interval_dir, "{scatter}-scattered.interval_list")).scatter)

#--- STATIC VARIABLE DECLARATION ---#
chroms = list(range(1,23)) # define autosome list
individual = config["individual"] # individual to process

#--- DYNAMIC VARIABLE DECLARATION ---#
outbase = config["output"]["directory"] + "/" + config["individual"]

#--- RULES ---#
localrules:
    create_intervals,
    create_reference_index

rule index_bams:
    input:
        bam = config["input_directory"]+"/{sample}.bam"
    output:
        bai = temp(config["output"]["directory"] + "/" + config["individual"] + "/tmp/bai/{sample}.bam.bai")
    conda:
        "../envs/variant_calling.yaml"
    threads:
        4
    resources:
        mem_mb = 4000,
        walltime = 120,
        lsf_extra = "-R select[mem>4000] rusage[mem=4000] span[hosts=1]"
    shell:
        """
        samtools index -@ {threads} -b {input.bam} {output.bai}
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
    resources:
        mem_mb = 4000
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
# (where each interval does not cross contig boundaries). Checkpoint will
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
        bam = config["input_directory"]+"/{sample}.bam",
        bai = rules.index_bams.output.bai,
        ref = config['genome_reference']['grch37'].replace(" ", ""),
        ref_index = rules.create_reference_index.output.index.replace(" ", ""),
        ref_dict = rules.create_reference_index.output.dictionary.replace(" ", ""),
        interval = lambda wildcards: f"{rules.create_intervals.output.intervals}/{wildcards.scatter}-scattered.interval_list".replace(" ","")
    output:
        gVCF = temp(outbase + "/gVCFs/{sample}.{scatter}.g.vcf.gz"),
        index = temp(outbase + "/gVCFs/{sample}.{scatter}.g.vcf.gz.tbi")
    conda:
        "../envs/variant_calling.yaml"
    threads:
        config['run_params']['haplotypecaller']['threads']
    resources:
        mem_mb = config['run_params']['haplotypecaller']['mem_mb'],
        walltime = 1440,  # 24 h in minutes
        lsf_extra = f'-R "select[mem>{int(config['run_params']['haplotypecaller']['mem_mb'])}] rusage[mem={int(config['run_params']['haplotypecaller']['mem_mb'])}] span[hosts=1]"'
    shell:
        """
        # Run HaplotypeCaller
        gatk HaplotypeCaller --java-options "-Xmx{resources.mem_mb}m" \
            --native-pair-hmm-threads {threads} \
            --emit-ref-confidence GVCF \
            --reference {input.ref} \
            --intervals {input.interval} \
            --output {output.gVCF} \
            --input {input.bam} \
            --read-index {input.bai}
        """

# Create a list of file patterns for aggregating in genomicDBimport
SAMPLE_PATTERN = config["input_directory"]+"/{sample}.bam"
SAMPLE_VALUES = glob_wildcards(SAMPLE_PATTERN).sample

rule genomicsDBimport:
# Make genomeDB across sample gVCFs
    input:
        gvcfs = expand(outbase + "/gVCFs/{sample}.{{scatter}}.g.vcf.gz",
                       sample = SAMPLE_VALUES),
        indices = expand(outbase + "/gVCFs/{sample}.{{scatter}}.g.vcf.gz.tbi",
                         sample = SAMPLE_VALUES),
        interval = lambda wildcards: f"{rules.create_intervals.output.intervals}/{wildcards.scatter}-scattered.interval_list".replace(" ","")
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
        walltime = 4320,  # 72 h in minutes
        lsf_extra = f'-R "select[mem>{int(config["run_params"]["genomicDBimport"]["mem_mb"])}] rusage[mem={int(config["run_params"]["genomicDBimport"]["mem_mb"])}] span[hosts=1]"'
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
        walltime = 2880,  # 48 h in minutes
        lsf_extra = f'-R "select[mem>{int(config["run_params"]["genotype_gvcfs"]["mem_mb"])}] rusage[mem={int(config["run_params"]["genotype_gvcfs"]["mem_mb"])}] span[hosts=1]"'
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
        walltime = 240,   # 4 h     in minutes
        lsf_extra = f'-R "select[mem>{int(config["run_params"]["liftover"]["mem_mb"])}] rusage[mem={int(config["run_params"]["liftover"]["mem_mb"])}] span[hosts=1]"'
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
        walltime = 1440,  # 24 h in minutes
        lsf_extra = f'-R "select[mem>{int(config["run_params"]["concatonate_vcfs"]["mem_mb"])}] rusage[mem={int(config["run_params"]["concatonate_vcfs"]["mem_mb"])}] span[hosts=1]"'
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
        walltime = 1440,  # 24 h in minutes
        lsf_extra = f'-R "select[mem>{int(config["run_params"]["concatonate_vcfs"]["mem_mb"])}] rusage[mem={int(config["run_params"]["concatonate_vcfs"]["mem_mb"])}] span[hosts=1]"'
        
    shell:
        """
        bcftools norm -m -any --threads {threads} -O z -o {output.vcf} {input.vcf}
        bcftools index --tbi --threads {threads} {output.vcf}
        """
