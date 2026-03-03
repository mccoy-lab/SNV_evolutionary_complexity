#!/usr/bin/env bash
#BSUB -J test_smk
#BSUB -q normal
#BSUB -n 1
#BSUB -R "select[mem>4000] rusage[mem=4000] span[hosts=1]"
#BSUB -M 4000
#BSUB -W 12:00
#BSUB -G team274
#BSUB -o /lustre/scratch126/cellgen/behjati/ac87/SCM/SNV_evolutionary_complexity/logs/%J.out
#BSUB -e /lustre/scratch126/cellgen/behjati/ac87/SCM/SNV_evolutionary_complexity/logs/%J.err

source ~/.bashrc
mamba activate smk8

PATH_PIPELINE='/lustre/scratch126/cellgen/behjati/ac87/SCM/SNV_evolutionary_complexity'

# Sanger LSF requires select[mem] == rusage[mem] (per-job, not per-core)
export SNAKEMAKE_LSF_MEMFMT=perjob

cd "${PATH_PIPELINE}"
mkdir -p logs

snakemake \
    --snakefile "${PATH_PIPELINE}/workflow/Snakefile" \
    --configfile "${PATH_PIPELINE}/config_sanger_test.yaml" \
    --profile "${PATH_PIPELINE}/profile_lsf/" \
    --conda-prefix "${PATH_PIPELINE}/.snakemake/conda" \
    --printshellcmds \
    "$@"   # pass any extra flags (e.g. -n for dry-run)
