#!/usr/bin/env bash
# =============================================================================
# LSF Job Status Script for Snakemake
# =============================================================================
# Called by Snakemake's --cluster-status hook to translate LSF job states into
# the three states Snakemake understands: running | success | failed
#
# Usage:
#   lsf_status.sh <job_id>
#
# LSF states and their mappings:
#   PEND, RUN, SSUSP, USUSP, PSUSP, WAIT  → running
#   DONE                                    → success
#   EXIT, ZOMBI, UNKWN                      → failed
# =============================================================================

set -euo pipefail

jobid="${1}"

# --- Query active job status ------------------------------------------------
output=$(bjobs -noheader -o "stat" "${jobid}" 2>/dev/null || true)

if [[ -z "${output}" ]]; then
    # Job not returned by bjobs (finished or unknown). Check accounting history.
    # bhist exit code is 0 whether or not the job is found; grep for "Done".
    if bhist -noheader "${jobid}" 2>/dev/null | grep -q "Done"; then
        echo "success"
    else
        # Job has disappeared without a "Done" record → treat as failed
        echo "failed"
    fi
    exit 0
fi

status=$(echo "${output}" | tr -d '[:space:]')

case "${status}" in
    RUN|PEND|WAIT|SSUSP|USUSP|PSUSP)
        echo "running"
        ;;
    DONE)
        echo "success"
        ;;
    EXIT|ZOMBI|UNKWN)
        echo "failed"
        ;;
    *)
        # Unknown state – assume still running to avoid premature failure
        echo "running"
        ;;
esac
