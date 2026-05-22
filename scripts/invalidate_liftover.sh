#!/usr/bin/env bash
# Remove work/<hash>/ directories listed by their short hash (e.g. "d8/578863").
#
# Reads short hashes from stdin (one per line, or as tabular `nextflow log`
# output where the hash is in column 2). Each short hash is expanded to
# work/<prefix>/<rest>* and rm -rf'd.
#
# Run from the directory that contains `work/`.
# Default is dry-run; pass --apply to actually delete.
#
# Examples:
#   nextflow log <run-name> -f hash,name | grep LIFTOVER_VCFS \
#       | ./invalidate_liftover.sh
#   ./invalidate_liftover.sh --apply < hashes.txt

set -euo pipefail

DRY_RUN=1
if [ "${1:-}" = "--apply" ]; then
    DRY_RUN=0
fi

if [ ! -d work ]; then
    echo "Error: no 'work/' directory here. Run from your Nextflow run root." >&2
    exit 1
fi

# Extract short hashes (xx/yyyyyy) from each line. Accepts whole `nextflow log`
# rows (we pluck column 2) and bare hashes.
hashes=$(awk '{
    for (i=1; i<=NF; i++) {
        if ($i ~ /^[0-9a-f]{2}\/[0-9a-f]{6,}$/) { print $i; break }
    }
}')

if [ -z "$hashes" ]; then
    echo "No short hashes found in input." >&2
    exit 1
fi

n=$(printf '%s\n' "$hashes" | wc -l)
echo "Read $n short hashes."

# Expand each to the matching work dir.
dirs=()
missing=0
while IFS= read -r h; do
    [ -z "$h" ] && continue
    matches=( work/"$h"* )
    if [ ! -e "${matches[0]}" ]; then
        echo "  (no match) work/$h*" >&2
        missing=$((missing+1))
        continue
    fi
    for d in "${matches[@]}"; do
        dirs+=("$d")
    done
done <<<"$hashes"

echo "Resolved ${#dirs[@]} work dirs (missing: $missing)."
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
