#!/usr/bin/env bash
# Invalidate cached LIFTOVER_VCFS + downstream (CONCATENATE_VCFS, SPLIT_MULTIALLELIC)
# work directories so `nextflow run ... -resume` re-executes them.
#
# Run from the directory that contains `work/`.
# Default is dry-run; pass --apply to actually delete.

set -euo pipefail

DRY_RUN=1
if [ "${1:-}" = "--apply" ]; then
    DRY_RUN=0
fi

if [ ! -d work ]; then
    echo "Error: no 'work/' directory here. Run from your Nextflow run root." >&2
    exit 1
fi

TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

# Match process scripts. Patterns chosen from each module's .command.sh.
grep -rl 'bcftools +liftover'   work/*/*/.command.sh 2>/dev/null | xargs -r -n1 dirname > "$TMP/liftover.txt"  || true
grep -rl 'gatk MergeVcfs'       work/*/*/.command.sh 2>/dev/null | xargs -r -n1 dirname > "$TMP/concat.txt"    || true
grep -rl 'bcftools norm -m -any' work/*/*/.command.sh 2>/dev/null | xargs -r -n1 dirname > "$TMP/split.txt"    || true

n_lift=$(wc -l <"$TMP/liftover.txt")
n_cat=$(wc -l <"$TMP/concat.txt")
n_split=$(wc -l <"$TMP/split.txt")

echo "Found:"
echo "  LIFTOVER_VCFS     : $n_lift dirs"
echo "  CONCATENATE_VCFS  : $n_cat dirs"
echo "  SPLIT_MULTIALLELIC: $n_split dirs"
echo

if [ "$n_lift" -eq 0 ] && [ "$n_cat" -eq 0 ] && [ "$n_split" -eq 0 ]; then
    echo "Nothing to do."
    exit 0
fi

echo "Sample paths:"
head -3 "$TMP/liftover.txt" "$TMP/concat.txt" "$TMP/split.txt" 2>/dev/null || true
echo

if [ "$DRY_RUN" -eq 1 ]; then
    echo "DRY RUN — no files deleted. Re-run with: $0 --apply"
    exit 0
fi

echo "Deleting..."
xargs -r rm -rf < "$TMP/liftover.txt"
xargs -r rm -rf < "$TMP/concat.txt"
xargs -r rm -rf < "$TMP/split.txt"
echo "Done. Now run: nextflow run main.nf -params-file ... -profile ... -resume"
