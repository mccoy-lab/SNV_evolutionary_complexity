#!/usr/bin/env bash
# Wiring test of the pipeline (nextflow -stub-run): no tools or data needed beyond nextflow.
# Two synthetic donors: d1 (unmatched ASCAT) and d2 (matched ASCAT, two normals pooled into one).
# Stub tasks write the clone names cloneA and cloneB, so the donors have BAMs with those names.
#
# Usage: tests/run_stub.sh [workdir]        (default: tests/.stub_work)
set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
root=$(dirname "$here")
work=${1:-$here/.stub_work}

rm -rf "$work"
mkdir -p "$work"

for d in d1 d2; do
    mkdir -p "$work/vcf/$d" "$work/bams/$d"
    touch "$work/vcf/$d/$d.grch38.vcf.gz" "$work/vcf/$d/$d.grch38.vcf.gz.tbi"
    # BAM names vary: only the sample name (as a whole word) and the .bam extension are required
    touch "$work/bams/$d/cloneA.bam" "$work/bams/$d/cloneB.sorted.dedup.bam" "$work/bams/$d/run1_nB_markdup.bam"
    mkdir -p "$work/bams/$d/nA"
    touch "$work/bams/$d/nA/nA1.bam" "$work/bams/$d/nA/nA2-final.bam" "$work/bams/$d/nA/nA10.bam"
done

cat > "$work/manifest.csv" <<CSV
dataset,donor,vcf_dir,bam_dir,sex,age,normals,exclude_libraries,ascat_mode,ascat_normal
test,d1,$work/vcf,$work/bams,M,50,nB:buccal,,unmatched,
test,d2,$work/vcf,$work/bams,F,,nA1:buccal;nA2:buccal,,matched,nA1;nA2
CSV

cat > "$work/params.json" <<JSON
{
    "manifest": "$work/manifest.csv",
    "vcf_joint": "{vcf_dir}/{donor}/{donor}.grch38.vcf.gz",
    "bam_folder": "{bam_dir}/{donor}",
    "output_folder": "$work/results",
    "resources_dir": "$work/resources"
}
JSON

echo "process { resourceLimits = [cpus: 4, memory: 16.GB, time: 4.h] }" > "$work/limits.config"

cd "$work"
nextflow run "$root/main.nf" -stub-run -profile local \
    -params-file "$work/params.json" -c "$work/limits.config" -w "$work/work" -ansi-log false

# every donor must have its final outputs
for d in d1 d2; do
    for f in snv_filter/$d.grch38.snv_filter.vcf.gz read_filter/$d.read_filter_plots.pdf phylo/$d.grch38.snv_pass.vcf.gz \
             phylo/$d.grch38.snv_pass.synthetic_germline.vcf.gz filter_stats/$d.filter_counts.pdf \
             filter_stats/$d.allele_fates.tsv.gz filter_stats/sample_qc/$d.sample_qc.pdf; do
        [ -e "$work/results/$d/$f" ] || { echo "MISSING: results/$d/$f" >&2; exit 1; }
    done
done
[ -e "$work/results/resources/site_mask.giab.bed" ] || { echo "MISSING: results/resources/site_mask.giab.bed" >&2; exit 1; }
[ -e "$work/results/filter_summary/filter_summary.pdf" ] || { echo "MISSING: results/filter_summary/filter_summary.pdf" >&2; exit 1; }
echo "OK: stub run of 2 donors complete"
