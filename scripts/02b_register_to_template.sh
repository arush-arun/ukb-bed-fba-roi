#!/bin/bash
#SBATCH --job-name=fba_register
#SBATCH --account=a_aibn
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/fba_logs/register_%A_%a.out
#SBATCH --error=/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/fba_logs/register_%A_%a.err
# ============================================================
# Phase 2b: Register all subjects to the population template
#
# Also computes the template mask intersection across all subjects.
#
# Usage:
#   Step A — register all subjects (array job):
#     sbatch --array=1-337 02b_register_to_template.sh register
#
#   Step B — compute template mask intersection (single job):
#     sbatch 02b_register_to_template.sh mask_intersection
# ============================================================

STEP=${1:?"Usage: sbatch [--array=1-N] 02b_register_to_template.sh <register|mask_intersection>"}

# ── Environment ────────────────────────────────────────────────
module purge
module use /sw/local/rocky8/noarch/neuro/software/neurocommand/local/containers/modules/
export APPTAINER_BINDPATH=/scratch,/QRISdata
ml mrtrix/3.0.8

# ── Directories ────────────────────────────────────────────────
FBA_DIR="/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/fba_processing"
SUBJECTS_DIR="${FBA_DIR}/subjects"
TEMPLATE_DIR="${FBA_DIR}/template"
TEMPLATE_FOD="${TEMPLATE_DIR}/wmfod_template.mif"

SUBJECT_LIST="/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/data/fba_subject_list.txt"

# ── STEP: register ─────────────────────────────────────────────
do_register() {
    local SUBJ_ID
    SUBJ_ID=$(sed -n "${SLURM_ARRAY_TASK_ID}p" "$SUBJECT_LIST")

    if [[ -z "$SUBJ_ID" ]]; then
        echo "ERROR: No subject for array index ${SLURM_ARRAY_TASK_ID}" >&2
        exit 1
    fi

    local SUBJ_DIR="${SUBJECTS_DIR}/${SUBJ_ID}"

    if [[ ! -f "${SUBJ_DIR}/wm_fod_norm.mif" ]]; then
        echo "ERROR: Missing normalised FOD for ${SUBJ_ID}" >&2
        exit 1
    fi

    echo "[${SUBJ_ID}] Registering to population template..."

    # Non-linear registration: subject FOD -> template FOD
    mrregister \
        "${SUBJ_DIR}/wm_fod_norm.mif" \
        "$TEMPLATE_FOD" \
        -mask1 "${SUBJ_DIR}/mask.mif" \
        -nl_warp "${SUBJ_DIR}/subject2template_warp.mif" \
                 "${SUBJ_DIR}/template2subject_warp.mif" \
        -nthreads ${SLURM_CPUS_PER_TASK} \
        -force

    echo "[${SUBJ_ID}] Warping mask to template space..."

    # Warp subject mask to template space
    mrtransform \
        "${SUBJ_DIR}/mask.mif" \
        -warp "${SUBJ_DIR}/subject2template_warp.mif" \
        -interp nearest \
        -datatype bit \
        "${SUBJ_DIR}/mask_in_template.mif" \
        -nthreads ${SLURM_CPUS_PER_TASK} \
        -force

    echo "[${SUBJ_ID}] Registration complete."
}

# ── STEP: mask_intersection ────────────────────────────────────
do_mask_intersection() {
    echo "Computing template mask intersection across all subjects..."

    # Collect all warped masks
    local MASK_FILES=()
    while IFS= read -r subj; do
        local MASK="${SUBJECTS_DIR}/${subj}/mask_in_template.mif"
        if [[ -f "$MASK" ]]; then
            MASK_FILES+=("$MASK")
        else
            echo "WARNING: Missing warped mask for ${subj} Do not proceed!"
        fi
    done < "$SUBJECT_LIST"

    echo "Found ${#MASK_FILES[@]} warped masks."

    # Intersection (voxel-wise minimum) of all masks
    mrmath "${MASK_FILES[@]}" min \
        "${TEMPLATE_DIR}/template_mask.mif" \
        -datatype bit \
        -force

    # Report mask stats
    echo "Template mask saved: ${TEMPLATE_DIR}/template_mask.mif"
    mrstats "${TEMPLATE_DIR}/template_mask.mif" -output count
}

# ── Main dispatcher ────────────────────────────────────────────
case "$STEP" in
    register)
        do_register
        ;;
    mask_intersection)
        do_mask_intersection
        ;;
    *)
        echo "Unknown step: $STEP"
        echo "Usage: sbatch [--array=1-N] 02b_register_to_template.sh <register|mask_intersection>"
        exit 1
        ;;
esac
