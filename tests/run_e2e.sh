#!/usr/bin/env bash
# Local end-to-end test of the forcecall entry on a synthetic dataset (no GATK, no cluster).
#
# Needs on PATH: nextflow, bcftools, samtools and a python with pysam (envs/forcecall.yaml).
# GATK is replaced by the test-only shim tests/e2e/gatk.
# On macOS two existing modules need GNU tools: CHECK_BAM_SORT uses `grep -P` and CHECK_RESOURCES uses
# bash >= 4 (`declare -A`). Point GNU_BIN at a directory with GNU grep and BASH4 at a bash >= 4 binary.
#
# Usage: tests/run_e2e.sh [workdir]        (default: tests/.e2e_work)
#   PYTHON=...  GNU_BIN=...  BASH4=...
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
root=$(dirname "$here")
work=${1:-$here/.e2e_work}
python=${PYTHON:-python}

rm -rf "$work"
mkdir -p "$work"
"$python" "$here/make_test_data.py" --outdir "$work/data"

cat > "$work/params.json" <<EOF
{
    "input_folder"  : "$work/data/bams",
    "existing_calls": "$work/data/calls/*.flag.vcf.gz",
    "individual"    : "TEST",
    "output_folder" : "$work/out",
    "grch38"        : "$work/data/ref/ref.fa",
    "aligned_to"    : "grch38",
    "scatter_count" : 5
}
EOF

cat > "$work/local.config" <<EOF
process.resourceLimits = [ memory: 12.GB, cpus: 4 ]
${BASH4:+process.shell = ['$BASH4', '-ue']}
EOF

export PATH="$here/e2e:${GNU_BIN:+$GNU_BIN:}$PATH"

(cd "$work" && nextflow run "$root/main.nf" -entry forcecall \
    -params-file params.json -profile local -c local.config)

"$python" "$here/check_e2e.py" "$work/out/TEST/TEST.grch38.vcf.gz" "$work/out/TEST/TEST.grch38.split.vcf.gz" "$work/data"
