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
# Snakemake is run FROM PATH_PIPELINE so that the relative path in the
# profile's cluster-status hook (workflow/scripts/lsf_status.sh) resolves
# correctly. The configfile is passed as an absolute path.
# =============================================================================

set -euo pipefail

source ~/.bashrc
mamba activate smk7

PATH_WD='/lustre/scratch126/cellgen/behjati/ac87/SCM/test'
PATH_PIPELINE='/lustre/scratch126/cellgen/behjati/ac87/SCM/SNV_evolutionary_complexity'

# Create log directory expected by the profile
mkdir -p "${PATH_WD}/logs"

cd "${PATH_PIPELINE}"

# Conda environments are pre-built on the login node via setup_envs.sh.
# The shared conda-prefix is declared in profile_lsf/config.yaml.
snakemake \
    --snakefile workflow/Snakefile \
    --configfile "${PATH_WD}/config_ebi_test.yaml" \
    --profile profile_lsf/ \
    --printshellcmds \
    "$@"   # pass any extra flags from the command line (e.g. -n for dry-run)
