#!/usr/bin/env bash
# Wiring test of the forcecall entry (nextflow -stub-run): no GATK and no cluster needed.
# Builds a small synthetic dataset (BAMs, existing calls, reference) and runs the entry twice:
# calls and BAMs in the same build, and GRCh37 calls on GRCh38 BAMs (lifted sites).
#
# Needs on PATH: nextflow, bcftools, samtools and a python with pysam (for the synthetic BAMs).
# On macOS two existing modules need GNU tools: CHECK_BAM_SORT uses `grep -P` and CHECK_RESOURCES uses
# bash >= 4 (`declare -A`). Point GNU_BIN at a directory with GNU grep and BASH4 at a bash >= 4 binary.
#
# Usage: tests/run_stub.sh [workdir]        (default: tests/.stub_work)
#   PYTHON=...  GNU_BIN=...  BASH4=...
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
root=$(dirname "$here")
work=${1:-$here/.stub_work}
python=${PYTHON:-python}

rm -rf "$work"
mkdir -p "$work"
"$python" "$here/make_test_data.py" --outdir "$work/data"

# a second copy of the reference plays GRCh37; the chain is not read in a stub run
cp "$work/data/ref/ref.fa" "$work/data/ref/ref37.fa"
samtools faidx "$work/data/ref/ref37.fa"
touch "$work/data/ref/dummy.chain.gz"

write_params() {   # $1 = output folder, $2 = extra json fields
cat > "$work/params_$1.json" <<JSON
{
    "input_folder"  : "$work/data/bams",
    "existing_calls": "$work/data/calls/*.flag.vcf.gz",
    "individual"    : "TEST",
    "output_folder" : "$work/$1",
    "grch38"        : "$work/data/ref/ref.fa",
    "aligned_to"    : "grch38",
    "scatter_count" : 5$2
}
JSON
}
write_params same ""
write_params lifted ",
    \"grch37\"               : \"$work/data/ref/ref37.fa\",
    \"chain\"                : \"$work/data/ref/dummy.chain.gz\",
    \"existing_calls_build\" : \"grch37\""

cat > "$work/local.config" <<EOF2
process.resourceLimits = [ memory: 12.GB, cpus: 4 ]
${BASH4:+process.shell = ['$BASH4', '-ue']}
EOF2

export PATH="${GNU_BIN:+$GNU_BIN:}$PATH"

for run in same lifted; do
    (cd "$work" && nextflow run "$root/main.nf" -entry forcecall -params-file "params_$run.json" \
        -profile local -c local.config -stub-run)
    for f in TEST.grch38.vcf.gz TEST.grch38.split.vcf.gz TEST.grch38.split.given.vcf.gz; do
        [ -e "$work/$run/TEST/$f" ] || { echo "FAIL ($run): missing $f"; exit 1; }
    done
done
[ -e "$work/lifted/TEST/sites/ref_flips.tsv" ] || { echo "FAIL (lifted): missing sites/ref_flips.tsv"; exit 1; }
echo "OK: forcecall wiring, same build and lifted sites"
