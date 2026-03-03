#!/usr/bin/env bash
#BSUB -J snakemake_head
#BSUB -q normal
#BSUB -n 1
#BSUB -R "select[mem>4000] rusage[mem=4000] span[hosts=1]"
#BSUB -M 4000
#BSUB -W 12:00
#BSUB -G team274
#BSUB -o /lustre/scratch126/cellgen/behjati/ac87/SCM/test/test/logs/%J.out
#BSUB -e /lustre/scratch126/cellgen/behjati/ac87/SCM/test/test/logs/%J.err

# =============================================================================
# Snakemake pipeline submission script
#
# PATH_WD        – working directory containing the config file
# PATH_PIPELINE  – repo clone (Snakefile, profile, scripts live here)
#
# Requires: snakemake>=8, snakemake-executor-plugin-lsf (see snakemake_env.yaml)
# The executor plugin handles job submission and status polling automatically.
# Pre-build conda environments on the login node with setup_envs.sh before
# the first run.
# =============================================================================

set -euo pipefail

source ~/.bashrc
mamba activate smk7

PATH_WD='/lustre/scratch126/cellgen/behjati/ac87/SCM/test'
PATH_PIPELINE='/lustre/scratch126/cellgen/behjati/ac87/SCM/SNV_evolutionary_complexity'

mkdir -p "${PATH_WD}/logs"

snakemake \
    --snakefile "${PATH_PIPELINE}/workflow/Snakefile" \
    --configfile "${PATH_WD}/config_ebi_test.yaml" \
    --profile "${PATH_PIPELINE}/profile_lsf/" \
    --conda-prefix "${PATH_PIPELINE}/.snakemake/conda" \
    --printshellcmds \
    "$@"   # pass any extra flags (e.g. -n for dry-run)
