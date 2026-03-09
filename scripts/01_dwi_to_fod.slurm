#!/bin/bash
#SBATCH --job-name=fba_dwi2fod
#SBATCH --account=a_aibn
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/fba_logs/dwi2fod_%A_%a.out
#SBATCH --error=/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/fba_logs/dwi2fod_%A_%a.err
# ============================================================
# Phase 1: DWI to FOD (Fibre Orientation Distributions)
#
# Steps per subject:
#   1. Convert QSIPrep AP DWI output to MRtrix .mif
#   2. Estimate per-subject response functions (dhollander)
#   3. Compute FODs via MSMT-CSD (using group-average response)
#   4. Intensity normalisation (mtnormalise)
#
# Usage:
#   Step A — estimate response functions (all subjects):
#     sbatch --array=1-338 01_dwi_to_fod.sh response
#
#   Step B — average response functions (single job, no array):
#     sbatch 01_dwi_to_fod.sh average_response
#
#   Step C — compute FODs + normalise (all subjects):
#     sbatch --array=1-338 01_dwi_to_fod.sh fod
# ============================================================

STEP=${1:?"Usage: sbatch [--array=1-N] 01_dwi_to_fod.sh <response|average_response|fod>"}

# ── Environment ────────────────────────────────────────────────
module purge
module use /sw/local/rocky8/noarch/neuro/software/neurocommand/local/containers/modules/
export APPTAINER_BINDPATH=/scratch,/QRISdata
ml mrtrix/3.0.8

# ── Directories ────────────────────────────────────────────────
QSIPREP_DIR="/scratch/user/uqahonne/ukb/bed_analysis/qsiprep_output_bed_controls_recovered"
FBA_DIR="/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/fba_processing"
SUBJECTS_DIR="${FBA_DIR}/subjects"
TEMPLATE_DIR="${FBA_DIR}/template"
LOG_DIR="/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/fba_logs"

# Subject list from Phase 0
SUBJECT_LIST="/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/data/fba_subject_list.txt"

mkdir -p "$FBA_DIR" "$SUBJECTS_DIR" "$TEMPLATE_DIR" "$LOG_DIR"

# ── Helper: get subject ID from array index ────────────────────
get_subject_id() {
    local subj
    subj=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SUBJECT_LIST")
    if [[ -z "$subj" ]]; then
        echo "ERROR: No subject found for array index ${SLURM_ARRAY_TASK_ID}" >&2
        exit 1
    fi
    echo "$subj"
}

# ── STEP: response ────────────────────────────────────────────
# Estimate per-subject response functions using dhollander algorithm
do_response() {
    local SUBJ_ID
    SUBJ_ID=$(get_subject_id)
    local SUBJ_DIR="${SUBJECTS_DIR}/${SUBJ_ID}"
    mkdir -p "$SUBJ_DIR"

    local DWI_NII="${QSIPREP_DIR}/sub-${SUBJ_ID}/ses-01/dwi/sub-${SUBJ_ID}_ses-01_acq-AP_space-ACPC_desc-preproc_dwi.nii.gz"
    local BVEC="${QSIPREP_DIR}/sub-${SUBJ_ID}/ses-01/dwi/sub-${SUBJ_ID}_ses-01_acq-AP_space-ACPC_desc-preproc_dwi.bvec"
    local BVAL="${QSIPREP_DIR}/sub-${SUBJ_ID}/ses-01/dwi/sub-${SUBJ_ID}_ses-01_acq-AP_space-ACPC_desc-preproc_dwi.bval"
    local MASK_NII="${QSIPREP_DIR}/sub-${SUBJ_ID}/ses-01/dwi/sub-${SUBJ_ID}_ses-01_acq-AP_space-ACPC_desc-brain_mask.nii.gz"

    # Check inputs exist
    for f in "$DWI_NII" "$BVEC" "$BVAL" "$MASK_NII"; do
        if [[ ! -f "$f" ]]; then
            echo "ERROR: Missing input file: $f" >&2
            exit 1
        fi
    done

    echo "[${SUBJ_ID}] Converting QSIPrep output to MRtrix format..."

    # Convert DWI to .mif with gradient table
    mrconvert "$DWI_NII" \
        -fslgrad "$BVEC" "$BVAL" \
        "${SUBJ_DIR}/dwi.mif" \
        -force -nthreads ${SLURM_CPUS_PER_TASK}

    # Convert brain mask
    mrconvert "$MASK_NII" \
        "${SUBJ_DIR}/mask.mif" \
        -force -nthreads ${SLURM_CPUS_PER_TASK}

    echo "[${SUBJ_ID}] Estimating response functions (dhollander)..."

    # Estimate multi-tissue response functions
    dwi2response dhollander \
        "${SUBJ_DIR}/dwi.mif" \
        "${SUBJ_DIR}/wm_response.txt" \
        "${SUBJ_DIR}/gm_response.txt" \
        "${SUBJ_DIR}/csf_response.txt" \
        -mask "${SUBJ_DIR}/mask.mif" \
        -voxels "${SUBJ_DIR}/response_voxels.mif" \
        -nthreads ${SLURM_CPUS_PER_TASK} \
        -force

    echo "[${SUBJ_ID}] Response function estimation complete."
}

# ── STEP: average_response ─────────────────────────────────────
# Average response functions PER SITE (run once, no array)
# UK Biobank sites: 11025 (Cheadle), 11026 (Reading), 11027 (Newcastle), 11028 (Bristol)
do_average_response() {
    echo "Averaging response functions per acquisition site..."
    mkdir -p "$TEMPLATE_DIR"

    SITE_LIST_DIR="/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/data"
    SITES=(11025 11026 11027 11028)

    for SITE in "${SITES[@]}"; do
        local SITE_FILE="${SITE_LIST_DIR}/site_${SITE}_subjects.txt"
        if [[ ! -f "$SITE_FILE" ]]; then
            echo "WARNING: Site subject list not found: ${SITE_FILE}, skipping site ${SITE}."
            continue
        fi

        local WM_FILES=()
        local GM_FILES=()
        local CSF_FILES=()

        while IFS= read -r subj; do
            local SUBJ_DIR="${SUBJECTS_DIR}/${subj}"
            if [[ -f "${SUBJ_DIR}/wm_response.txt" ]]; then
                WM_FILES+=("${SUBJ_DIR}/wm_response.txt")
                GM_FILES+=("${SUBJ_DIR}/gm_response.txt")
                CSF_FILES+=("${SUBJ_DIR}/csf_response.txt")
            else
                echo "WARNING: Missing response for subject ${subj} (site ${SITE}), skipping."
            fi
        done < "$SITE_FILE"

        echo "Site ${SITE}: found ${#WM_FILES[@]} subjects with response functions."

        if [[ ${#WM_FILES[@]} -lt 5 ]]; then
            echo "WARNING: Too few subjects for site ${SITE}, skipping per-site average."
            continue
        fi

        responsemean "${WM_FILES[@]}" "${TEMPLATE_DIR}/site_${SITE}_wm_response.txt" -force
        responsemean "${GM_FILES[@]}" "${TEMPLATE_DIR}/site_${SITE}_gm_response.txt" -force
        responsemean "${CSF_FILES[@]}" "${TEMPLATE_DIR}/site_${SITE}_csf_response.txt" -force

        echo "Site ${SITE} average response saved."
        echo "  WM response:"
        cat "${TEMPLATE_DIR}/site_${SITE}_wm_response.txt"
    done

    echo ""
    echo "Per-site average response functions saved to ${TEMPLATE_DIR}/"
}

# ── STEP: fod ──────────────────────────────────────────────────
# Compute FODs using per-site average response, then normalise
do_fod() {
    local SUBJ_ID
    SUBJ_ID=$(get_subject_id)
    local SUBJ_DIR="${SUBJECTS_DIR}/${SUBJ_ID}"

    # Look up subject's site from per-site subject lists
    SITE_LIST_DIR="/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/data"
    local SITE=""
    for S in 11025 11026 11027 11028; do
        if grep -qw "$SUBJ_ID" "${SITE_LIST_DIR}/site_${S}_subjects.txt" 2>/dev/null; then
            SITE=$S
            break
        fi
    done

    if [[ -z "$SITE" ]]; then
        echo "ERROR: Could not determine site for subject ${SUBJ_ID}" >&2
        exit 1
    fi

    echo "[${SUBJ_ID}] Site: ${SITE}"

    # Check that per-site response functions exist
    for tissue in wm gm csf; do
        if [[ ! -f "${TEMPLATE_DIR}/site_${SITE}_${tissue}_response.txt" ]]; then
            echo "ERROR: Site ${SITE} ${tissue} response not found. Run 'average_response' step first." >&2
            exit 1
        fi
    done

    echo "[${SUBJ_ID}] Computing MSMT-CSD FODs (using site ${SITE} response)..."

    # Multi-shell multi-tissue CSD using per-site average response
    dwi2fod msmt_csd \
        "${SUBJ_DIR}/dwi.mif" \
        "${TEMPLATE_DIR}/site_${SITE}_wm_response.txt" "${SUBJ_DIR}/wm_fod.mif" \
        "${TEMPLATE_DIR}/site_${SITE}_gm_response.txt" "${SUBJ_DIR}/gm.mif" \
        "${TEMPLATE_DIR}/site_${SITE}_csf_response.txt" "${SUBJ_DIR}/csf.mif" \
        -mask "${SUBJ_DIR}/mask.mif" \
        -nthreads ${SLURM_CPUS_PER_TASK} \
        -force

    echo "[${SUBJ_ID}] Intensity normalisation (mtnormalise)..."

    # Joint bias field correction and intensity normalisation
    mtnormalise \
        "${SUBJ_DIR}/wm_fod.mif" "${SUBJ_DIR}/wm_fod_norm.mif" \
        "${SUBJ_DIR}/gm.mif" "${SUBJ_DIR}/gm_norm.mif" \
        "${SUBJ_DIR}/csf.mif" "${SUBJ_DIR}/csf_norm.mif" \
        -mask "${SUBJ_DIR}/mask.mif" \
        -nthreads ${SLURM_CPUS_PER_TASK} \
        -force

    echo "[${SUBJ_ID}] FOD computation and normalisation complete."
}

# ── Main dispatcher ────────────────────────────────────────────
case "$STEP" in
    response)
        do_response
        ;;
    average_response)
        do_average_response
        ;;
    fod)
        do_fod
        ;;
    *)
        echo "Unknown step: $STEP"
        echo "Usage: sbatch [--array=1-N] 01_dwi_to_fod.sh <response|average_response|fod>"
        exit 1
        ;;
esac
