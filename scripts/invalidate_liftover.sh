#!/usr/bin/env bash
# Find and remove all work/ subdirectories that ran LIFTOVER_VCFS, so that
# `nextflow run ... -resume` re-executes them.
#
# Self-contained: scans work/ for tasks whose .command.sh contains the
# liftover signature. No piping required.
#
# Run from the directory that contains `work/`.
# Default is dry-run; pass --apply to delete.

set -euo pipefail

DRY_RUN=1
if [ "${1:-}" = "--apply" ]; then
    DRY_RUN=0
fi

if [ ! -d work ]; then
    echo "Error: no 'work/' directory here. Run from your Nextflow run root." >&2
    exit 1
fi

# Locate every .command.sh under work/ that ran bcftools +liftover.
mapfile -t dirs < <(
    find work -maxdepth 3 -name .command.sh -print0 2>/dev/null \
      | xargs -0 grep -l 'bcftools +liftover' 2>/dev/null \
      | xargs -n1 dirname
)

echo "Found ${#dirs[@]} LIFTOVER_VCFS work dirs."
[ ${#dirs[@]} -gt 0 ] && printf '  %s\n' "${dirs[@]:0:3}" "..."

if [ ${#dirs[@]} -eq 0 ]; then
    exit 0
fi

if [ "$DRY_RUN" -eq 1 ]; then
    echo
    echo "DRY RUN — no files deleted. Re-run with: $0 --apply"
    exit 0
fi

echo
echo "Deleting..."
rm -rf -- "${dirs[@]}"
echo "Done. Now run: nextflow run main.nf -params-file ... -profile ... -resume"
