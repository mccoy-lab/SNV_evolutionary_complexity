#!/usr/bin/env bash
# =============================================================================
# download_resources.sh
#
# Downloads public reference files required by the SNV evolutionary complexity
# pipeline. Files are placed in the resources/ directory to match the paths
# expected by config.yaml.
#
# Required tools: wget (or curl), and optionally gsutil for Google Cloud files.
#
# Usage: bash download_resources.sh [--outdir <path>]
#   --outdir   Directory to write files into (default: resources/)
# =============================================================================

set -euo pipefail

# ---------------------------------------------------------------------------
# Parse arguments
# ---------------------------------------------------------------------------
OUTDIR="resources"

while [[ $# -gt 0 ]]; do
    case "$1" in
        --outdir)
            OUTDIR="$2"
            shift 2
            ;;
        *)
            echo "Unknown argument: $1" >&2
            exit 1
            ;;
    esac
done

mkdir -p "${OUTDIR}"

# ---------------------------------------------------------------------------
# Helper: prefer wget, fall back to curl
# ---------------------------------------------------------------------------
download() {
    local url="$1"
    local outfile="$2"

    if [[ -f "${outfile}" ]]; then
        echo "[SKIP] ${outfile} already exists."
        return
    fi

    echo "[INFO] Downloading $(basename "${outfile}") ..."
    if command -v wget &>/dev/null; then
        wget --continue --show-progress -O "${outfile}" "${url}"
    elif command -v curl &>/dev/null; then
        curl -L --continue-at - -o "${outfile}" "${url}"
    else
        echo "[ERROR] Neither wget nor curl found. Please install one." >&2
        exit 1
    fi
    echo "[DONE] ${outfile}"
}

# ---------------------------------------------------------------------------
# Helper: download via gsutil (Google Cloud Storage)
# ---------------------------------------------------------------------------
gsutil_download() {
    local gs_uri="$1"
    local outfile="$2"

    if [[ -f "${outfile}" ]]; then
        echo "[SKIP] ${outfile} already exists."
        return
    fi

    if ! command -v gsutil &>/dev/null; then
        echo "[ERROR] gsutil not found. Install the Google Cloud SDK:" >&2
        echo "        https://cloud.google.com/sdk/docs/install" >&2
        exit 1
    fi

    echo "[INFO] Downloading $(basename "${outfile}") via gsutil ..."
    gsutil -m cp "${gs_uri}" "${outfile}"
    echo "[DONE] ${outfile}"
}

# ===========================================================================
# 1. GRCh37 reference — hs37d5.fa
#    Source: 1000 Genomes Project / EMBL-EBI FTP
#    (phase 2 assembly with decoy sequences, used as GRCh37 in this pipeline)
# ===========================================================================
GRCH37_FA="${OUTDIR}/hs37d5.fa"
GRCH37_FA_GZ="${GRCH37_FA}.gz"
GRCH37_URL="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/phase2_reference_assembly_sequence/hs37d5.fa.gz"

download "${GRCH37_URL}" "${GRCH37_FA_GZ}"

if [[ ! -f "${GRCH37_FA}" ]]; then
    echo "[INFO] Decompressing hs37d5.fa.gz ..."
    gunzip -k "${GRCH37_FA_GZ}"
    echo "[DONE] ${GRCH37_FA}"
fi

# Index (optional but recommended)
if command -v samtools &>/dev/null && [[ ! -f "${GRCH37_FA}.fai" ]]; then
    echo "[INFO] Indexing hs37d5.fa ..."
    samtools faidx "${GRCH37_FA}"
fi

# ===========================================================================
# 2. GRCh38 reference — GRCh38.d1.vd1.fa
#    Source: GDC (NCI Genomic Data Commons) — the standard GDC GRCh38 + viral
#    decoy (d1) + unplaced contigs (vd1) reference.
#    GDC file UUID: 254f697d-310d-4d7d-a27b-27fbf767a834
#    NOTE: GDC delivers this as a .tar.gz; we download, decompress, and untar.
# ===========================================================================
GRCH38_FA="${OUTDIR}/GRCh38.d1.vd1.fa"
GRCH38_TARGZ="${OUTDIR}/GRCh38.d1.vd1.fa.tar.gz"
GRCH38_URL="https://api.gdc.cancer.gov/data/254f697d-310d-4d7d-a27b-27fbf767a834"

download "${GRCH38_URL}" "${GRCH38_TARGZ}"

if [[ ! -f "${GRCH38_FA}" ]]; then
    echo "[INFO] Extracting GRCh38.d1.vd1.fa from tar.gz ..."
    tar -xzf "${GRCH38_TARGZ}" -C "${OUTDIR}/"
    echo "[DONE] ${GRCH38_FA}"
fi

# Index (optional but recommended)
if command -v samtools &>/dev/null && [[ ! -f "${GRCH38_FA}.fai" ]]; then
    echo "[INFO] Indexing GRCh38.d1.vd1.fa ..."
    samtools faidx "${GRCH38_FA}"
fi

# ===========================================================================
# 3. hg19 → hg38 LiftOver chain file — hg19ToHg38.over.chain.gz
#    Source: UCSC Genome Browser downloads
# ===========================================================================
CHAIN_FILE="${OUTDIR}/hg19ToHg38.over.chain.gz"
CHAIN_URL="https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz"

download "${CHAIN_URL}" "${CHAIN_FILE}"

# ===========================================================================
# Summary
# ===========================================================================
echo ""
echo "====================================================================="
echo " Resource download complete. Files written to: ${OUTDIR}/"
echo "====================================================================="
ls -lh "${OUTDIR}/"
