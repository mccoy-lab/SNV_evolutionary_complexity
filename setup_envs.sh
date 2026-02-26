#!/usr/bin/env bash
# =============================================================================
# One-time interactive setup: create all Snakemake conda environments on the
# login node (which has internet access). Compute nodes do not.
#
# Run this ONCE from the login node before submitting the pipeline:
#   bash setup_envs.sh
#
# Re-run whenever a workflow/envs/*.yaml file is modified.
# =============================================================================

set -euo pipefail

source ~/.bashrc
mamba activate smk7

PATH_WD='/lustre/scratch126/cellgen/behjati/ac87/SCM/test'
PATH_PIPELINE='/lustre/scratch126/cellgen/behjati/ac87/SCM/SNV_evolutionary_complexity'
CONDA_PREFIX='/lustre/scratch126/cellgen/behjati/ac87/SCM/conda_envs'

cd "${PATH_PIPELINE}"

echo "[$(date)] Building Snakemake conda environments into ${CONDA_PREFIX} ..."

snakemake \
    --snakefile workflow/Snakefile \
    --configfile "${PATH_WD}/config_ebi_test.yaml" \
    --use-conda \
    --conda-prefix "${CONDA_PREFIX}" \
    --conda-create-envs-only

echo "[$(date)] Done. You can now submit the pipeline with: bsub < run_pipeline.sh"
