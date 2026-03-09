#!/bin/bash
#SBATCH --job-name=fba_dwi2fod
#SBATCH --account=a_aibn
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/user/uqahonne/ukb/bed_analysis/fba_logs/dwi2fod_%A_%a.out
#SBATCH --error=/scratch/user/uqahonne/ukb/bed_analysis/fba_logs/dwi2fod_%A_%a.err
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
ml mrtrix3

# ── Directories ────────────────────────────────────────────────
QSIPREP_DIR="/scratch/user/uqahonne/ukb/bed_analysis/qsiprep_output_bed_controls_recovered"
FBA_DIR="/scratch/user/uqahonne/ukb/bed_analysis/fba_processing"
SUBJECTS_DIR="${FBA_DIR}/subjects"
TEMPLATE_DIR="${FBA_DIR}/template"
LOG_DIR="/scratch/user/uqahonne/ukb/bed_analysis/fba_logs"

# Subject list from Phase 0
SUBJECT_LIST="/home/uqahonne/uq/ukb/project_ukb_roi_FBA/data/fba_subject_list.txt"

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
# Average response functions across all subjects (run once, no array)
do_average_response() {
    echo "Averaging response functions across all subjects..."
    mkdir -p "$TEMPLATE_DIR"

    # Collect all response function files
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
            echo "WARNING: Missing response for subject ${subj}, skipping."
        fi
    done < "$SUBJECT_LIST"

    echo "Found ${#WM_FILES[@]} subjects with response functions."

    responsemean "${WM_FILES[@]}" "${TEMPLATE_DIR}/group_average_wm_response.txt" -force
    responsemean "${GM_FILES[@]}" "${TEMPLATE_DIR}/group_average_gm_response.txt" -force
    responsemean "${CSF_FILES[@]}" "${TEMPLATE_DIR}/group_average_csf_response.txt" -force

    echo "Group-average response functions saved to ${TEMPLATE_DIR}/"
    echo "WM response:"
    cat "${TEMPLATE_DIR}/group_average_wm_response.txt"
    echo "GM response:"
    cat "${TEMPLATE_DIR}/group_average_gm_response.txt"
    echo "CSF response:"
    cat "${TEMPLATE_DIR}/group_average_csf_response.txt"
}

# ── STEP: fod ──────────────────────────────────────────────────
# Compute FODs using group-average response, then normalise
do_fod() {
    local SUBJ_ID
    SUBJ_ID=$(get_subject_id)
    local SUBJ_DIR="${SUBJECTS_DIR}/${SUBJ_ID}"

    # Check that group-average response functions exist
    for tissue in wm gm csf; do
        if [[ ! -f "${TEMPLATE_DIR}/group_average_${tissue}_response.txt" ]]; then
            echo "ERROR: Group-average ${tissue} response not found. Run 'average_response' step first." >&2
            exit 1
        fi
    done

    echo "[${SUBJ_ID}] Computing MSMT-CSD FODs..."

    # Multi-shell multi-tissue CSD using group-average response
    dwi2fod msmt_csd \
        "${SUBJ_DIR}/dwi.mif" \
        "${TEMPLATE_DIR}/group_average_wm_response.txt" "${SUBJ_DIR}/wm_fod.mif" \
        "${TEMPLATE_DIR}/group_average_gm_response.txt" "${SUBJ_DIR}/gm.mif" \
        "${TEMPLATE_DIR}/group_average_csf_response.txt" "${SUBJ_DIR}/csf.mif" \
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
