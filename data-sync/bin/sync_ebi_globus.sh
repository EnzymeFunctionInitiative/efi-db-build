#!/usr/bin/env bash
set -euo pipefail

# --- Usage check ---
usage() {
    echo "Usage: $(basename "$0") <base|ena> [--dry-run]"
    echo "  base      Sync base EFI tools data (UniProt, AlphaFold, InterPro, Pfam, Taxonomy)"
    echo "  ena       Sync ENA data (con-std_latest, wgs/public, wgs/suppressed)"
    echo "  --dry-run Generate and display the batch file without submitting a transfer"
    exit 1
}

if [[ $# -lt 1 ]]; then
    usage
fi

TARGET="$1"
DRY_RUN=false
if [[ "${2:-}" == "--dry-run" ]]; then
    DRY_RUN=true
elif [[ -n "${2:-}" ]]; then
    usage
fi

# --- Configuration ---
SCRIPT_BIN_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPT_HOME="${SCRIPT_BIN_DIR}/.."
CONF_DIR="${SCRIPT_HOME}/conf"
LOG_DIR="${SCRIPT_HOME}/logs"
TIMESTAMP="$(date +%Y%m%d_%H%M%S)"
DEST_ROOT="$(pwd)"

case "${TARGET}" in
    base)
        MANIFEST_FILE="${CONF_DIR}/efi_base_manifest.txt"
        LABEL_PREFIX="efi-base-sync"
        ;;
    ena)
        MANIFEST_FILE="${CONF_DIR}/ena_manifest.txt"
        LABEL_PREFIX="efi-ena-sync"
        ;;
    *)
        echo "ERROR: Invalid target '${TARGET}'. Must be 'base' or 'ena'."
        usage
        ;;
esac

LOG_FILE="${LOG_DIR}/${LABEL_PREFIX}_${TIMESTAMP}.log"
BATCH_FILE="${LOG_DIR}/${LABEL_PREFIX}_batch_${TIMESTAMP}.txt"

mkdir -p "${LOG_DIR}"

if [[ ! -f "${MANIFEST_FILE}" ]]; then
    echo "ERROR: Manifest file not found: ${MANIFEST_FILE}" | tee -a "${LOG_FILE}"
    exit 1
fi

# --- Locate credentials file ---
if [[ -f "${CONF_DIR}/globus_ebi.env" ]]; then
    ENV_FILE="${CONF_DIR}/globus_ebi.env"
else
    ENV_FILE="${HOME}/.globus_ebi.env"
fi

if [[ ! -f "${ENV_FILE}" ]]; then
    echo "ERROR: Could not find credentials file in ${CONF_DIR}/globus_ebi.env or ${HOME}/.globus_ebi.env" | tee -a "${LOG_FILE}"
    exit 1
fi

echo "[$(date -Is)] Target: ${TARGET} | Manifest: ${MANIFEST_FILE}" | tee -a "${LOG_FILE}"
echo "[$(date -Is)] Using credentials file: ${ENV_FILE}" | tee -a "${LOG_FILE}"
# shellcheck source=/dev/null
source "${ENV_FILE}"

# Verify required variables
for var in GLOBUS_CLI_CLIENT_ID GLOBUS_CLI_CLIENT_SECRET EBI_COLLECTION_ID EFI_GUEST_COLLECTION_ID; do
    if [[ -z "${!var:-}" ]]; then
        echo "ERROR: Required variable ${var} is not set in ${ENV_FILE}" | tee -a "${LOG_FILE}"
        exit 1
    fi
done

if ! command -v globus >/dev/null 2>&1; then
    echo "ERROR: 'globus' CLI not found in PATH." | tee -a "${LOG_FILE}"
    exit 1
fi

# --- Build Globus batch file from manifest ---
: > "${BATCH_FILE}"
while IFS= read -r line || [[ -n "${line}" ]]; do
    # Skip blank lines and comments
    [[ -z "${line// /}" || "${line}" =~ ^[[:space:]]*# ]] && continue

    entry_type="$(awk '{print $1}' <<< "${line}")"
    rel_path="$(awk '{print $2}' <<< "${line}")"

    src_path="${SOURCE_PREFIX}${rel_path}"
    dest_path="${DEST_ROOT%/}${rel_path}"

    if [[ "${entry_type}" == "file" ]]; then
        echo "\"${src_path}\" \"${dest_path}\"" >> "${BATCH_FILE}"
    elif [[ "${entry_type}" == "dir" ]]; then
        echo "--recursive \"${src_path%/}/\" \"${dest_path%/}/\"" >> "${BATCH_FILE}"
    else
        echo "WARNING: Unknown entry type '${entry_type}' for ${rel_path}, skipping." | tee -a "${LOG_FILE}"
    fi
done < "${MANIFEST_FILE}"

echo "[$(date -Is)] Generated batch file: ${BATCH_FILE}" | tee -a "${LOG_FILE}"

if [[ "${DRY_RUN}" == true ]]; then
    echo "--- DRY RUN (${TARGET}): Batch File Contents ---"
    cat "${BATCH_FILE}"
    echo "-----------------------------------------------"
    echo "Dry run complete. No transfer was submitted."
    exit 0
fi

# --- Confirm destination directory ---
echo "Target '${TARGET}' will be downloaded into: ${DEST_ROOT}"
read -r -p "Continue and submit Globus transfer? [y/N] " CONFIRM
if [[ ! "${CONFIRM}" =~ ^[Yy]$ ]]; then
    echo "[$(date -Is)] Transfer cancelled by user." | tee -a "${LOG_FILE}"
    exit 0
fi

# --- Submit Globus Transfer ---
echo "[$(date -Is)] Submitting Globus transfer (${LABEL_PREFIX}) from ${EBI_COLLECTION_ID} to ${EFI_GUEST_COLLECTION_ID}..." | tee -a "${LOG_FILE}"

TASK_OUTPUT="$(
    globus transfer \
        --batch "${BATCH_FILE}" \
        --sync-level mtime \
        --delete \
        --skip-source-errors \
        --preserve-timestamp \
        --verify-checksum \
        --notify on \
        --label "${LABEL_PREFIX}-${TIMESTAMP}" \
        "${EBI_COLLECTION_ID}" \
        "${EFI_GUEST_COLLECTION_ID}" 2>&1
)"

echo "${TASK_OUTPUT}" | tee -a "${LOG_FILE}"
echo "[$(date -Is)] Done. Monitor progress in Globus Web App or with 'globus task list'." | tee -a "${LOG_FILE}"
