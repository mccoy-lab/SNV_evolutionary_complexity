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
mamba activate smk8

PATH_PIPELINE='/lustre/scratch126/cellgen/behjati/ac87/SCM/SNV_evolutionary_complexity'

cd "${PATH_PIPELINE}"

echo "[$(date)] Building Snakemake conda environments ..."

# Use a minimal helper Snakefile that explicitly references all env yamls.
# The main Snakefile cannot be used here because liftover.yaml is only
# reachable after the create_intervals checkpoint resolves at runtime,
# meaning --conda-create-envs-only would silently skip it.
snakemake \
    --snakefile workflow/create_envs.smk \
    --use-conda \
    --conda-prefix "${PATH_PIPELINE}/.snakemake/conda" \
    --conda-create-envs-only \
    --cores 1

# Clean up the sentinel touch files created by the helper rules
rm -rf tmp_env_setup/

echo "[$(date)] Done. You can now submit the pipeline with: bsub < run_pipeline.sh"
