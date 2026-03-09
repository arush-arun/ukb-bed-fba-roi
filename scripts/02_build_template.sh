#!/bin/bash
#SBATCH --job-name=fba_template
#SBATCH --account=a_aibn
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=48:00:00
#SBATCH --output=/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/fba_logs/template_%j.out
#SBATCH --error=/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/fba_logs/template_%j.err
# ============================================================
# Phase 2a: Build study-specific FOD population template
#
# Uses 60 balanced subjects (30 BED + 30 Control) selected by
# 02_select_template_subjects.py
#
# Run as a single job (no array):
#   sbatch 02_build_template.sh
# ============================================================

# ── Environment ────────────────────────────────────────────────
module purge
module use /sw/local/rocky8/noarch/neuro/software/neurocommand/local/containers/modules/
export APPTAINER_BINDPATH=/scratch,/QRISdata
ml mrtrix/3.0.8

# ── Directories ────────────────────────────────────────────────
FBA_DIR="/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/fba_processing"
SUBJECTS_DIR="${FBA_DIR}/subjects"
TEMPLATE_DIR="${FBA_DIR}/template"

TEMPLATE_SUBJECTS="/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/data/template_subjects.txt"

mkdir -p "${TEMPLATE_DIR}/fod_input" "${TEMPLATE_DIR}/mask_input"

# ── Prepare input symlinks ─────────────────────────────────────
echo "Preparing template input from selected subjects..."
N=0
while IFS= read -r subj; do
    FOD="${SUBJECTS_DIR}/${subj}/wm_fod_norm.mif"
    MASK="${SUBJECTS_DIR}/${subj}/mask.mif"

    if [[ -f "$FOD" && -f "$MASK" ]]; then
        ln -sf "$FOD" "${TEMPLATE_DIR}/fod_input/${subj}.mif"
        ln -sf "$MASK" "${TEMPLATE_DIR}/mask_input/${subj}.mif"
        N=$((N + 1))
    else
        echo "WARNING: Missing FOD/mask for ${subj}, skipping."
    fi
done < "$TEMPLATE_SUBJECTS"

echo "Template will be built from ${N} subjects."

if [[ $N -lt 20 ]]; then
    echo "ERROR: Too few subjects (${N}) for template. Check Phase 1 outputs." >&2
    exit 1
fi

# ── Build population template ──────────────────────────────────
echo "Building FOD population template (this will take many hours)..."

population_template \
    "${TEMPLATE_DIR}/fod_input" \
    "${TEMPLATE_DIR}/wmfod_template.mif" \
    -mask_dir "${TEMPLATE_DIR}/mask_input" \
    -voxel_size 1.25 \
    -nthreads ${SLURM_CPUS_PER_TASK} \
    -force

echo "Template construction complete: ${TEMPLATE_DIR}/wmfod_template.mif"
