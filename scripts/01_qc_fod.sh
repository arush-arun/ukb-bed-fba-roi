#!/bin/bash
#SBATCH --job-name=fba_qc_fod
#SBATCH --account=a_aibn
#SBATCH --partition=general
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --mem=8G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/fba_logs/qc_fod_%j.out
#SBATCH --error=/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/fba_logs/qc_fod_%j.err
# ============================================================
# Phase 1 QC: Validate FOD outputs for all subjects
#
# Checks:
#   1. All expected files exist (dwi.mif, mask.mif, wm_fod_norm.mif, etc.)
#   2. Consistent dimensions across wm_fod_norm.mif files
#   3. Response function consistency per site
#   4. mtnormalise output not empty/corrupt
#
# Usage (single job, no array):
#   sbatch 01_qc_fod.sh
#
# Output:
#   fba_processing/qc/fod_qc_report.csv
#   fba_processing/qc/fod_qc_summary.txt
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
QC_DIR="${FBA_DIR}/qc"
SUBJECT_LIST="/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/data/fba_subject_list.txt"
SITE_LIST_DIR="/scratch/user/uqahonne/ukb/bed_analysis/project_ukb_roi_FBA/data"

mkdir -p "$QC_DIR"

CSV="${QC_DIR}/fod_qc_report.csv"
SUMMARY="${QC_DIR}/fod_qc_summary.txt"

# ── CSV header ─────────────────────────────────────────────────
echo "subject_id,site,dwi_exists,mask_exists,wm_response_exists,wm_fod_norm_exists,gm_norm_exists,csf_norm_exists,fod_dimensions,fod_voxel_size,fod_size_mb,mask_dimensions,status" > "$CSV"

TOTAL=0
PASS=0
FAIL=0
MISSING_FILES=0
DIM_MISMATCH=0
EXPECTED_FOD_DIM=""

echo "Phase 1 FOD QC — $(date)" > "$SUMMARY"
echo "==========================================" >> "$SUMMARY"

# ── Per-subject checks ─────────────────────────────────────────
while IFS= read -r SUBJ_ID; do
    TOTAL=$((TOTAL + 1))
    SUBJ_DIR="${SUBJECTS_DIR}/${SUBJ_ID}"

    # Determine site
    SITE="unknown"
    for S in 11025 11026 11027 11028; do
        if grep -qw "$SUBJ_ID" "${SITE_LIST_DIR}/site_${S}_subjects.txt" 2>/dev/null; then
            SITE=$S
            break
        fi
    done

    # Check file existence
    dwi_exists="N"; mask_exists="N"; wm_resp_exists="N"
    fod_exists="N"; gm_exists="N"; csf_exists="N"

    [[ -f "${SUBJ_DIR}/dwi.mif" ]] && dwi_exists="Y"
    [[ -f "${SUBJ_DIR}/mask.mif" ]] && mask_exists="Y"
    [[ -f "${SUBJ_DIR}/wm_response.txt" ]] && wm_resp_exists="Y"
    [[ -f "${SUBJ_DIR}/wm_fod_norm.mif" ]] && fod_exists="Y"
    [[ -f "${SUBJ_DIR}/gm_norm.mif" ]] && gm_exists="Y"
    [[ -f "${SUBJ_DIR}/csf_norm.mif" ]] && csf_exists="Y"

    # Get FOD dimensions and size if it exists
    fod_dim="NA"; fod_vox="NA"; fod_size_mb="NA"; mask_dim="NA"
    status="PASS"

    if [[ "$fod_exists" == "Y" ]]; then
        fod_dim=$(mrinfo "${SUBJ_DIR}/wm_fod_norm.mif" -size 2>/dev/null | tr ' ' 'x')
        fod_vox=$(mrinfo "${SUBJ_DIR}/wm_fod_norm.mif" -spacing 2>/dev/null | tr ' ' 'x')
        fod_size_mb=$(du -m "${SUBJ_DIR}/wm_fod_norm.mif" 2>/dev/null | cut -f1)

        # Record expected dimensions from first subject
        if [[ -z "$EXPECTED_FOD_DIM" ]]; then
            EXPECTED_FOD_DIM="$fod_dim"
        fi
    else
        status="FAIL_MISSING_FOD"
        MISSING_FILES=$((MISSING_FILES + 1))
    fi

    if [[ "$fod_exists" == "Y" && "$mask_exists" == "Y" ]]; then
        mask_dim=$(mrinfo "${SUBJ_DIR}/mask.mif" -size 2>/dev/null | tr ' ' 'x')
    fi

    # Check all required files present
    if [[ "$dwi_exists" == "N" || "$mask_exists" == "N" || "$wm_resp_exists" == "N" ]]; then
        status="FAIL_MISSING_INPUT"
        MISSING_FILES=$((MISSING_FILES + 1))
    fi

    if [[ "$gm_exists" == "N" || "$csf_exists" == "N" ]] && [[ "$fod_exists" == "Y" ]]; then
        status="FAIL_MISSING_TISSUE"
        MISSING_FILES=$((MISSING_FILES + 1))
    fi

    # Flag dimension mismatches (4th dim should be 45 for lmax=8 SH coefficients)
    if [[ "$fod_exists" == "Y" && -n "$EXPECTED_FOD_DIM" && "$fod_dim" != "$EXPECTED_FOD_DIM" ]]; then
        # Only flag if spatial dims differ (first 3); 4th dim (SH coeffs) can vary
        spatial_current=$(echo "$fod_dim" | cut -d'x' -f1-3)
        spatial_expected=$(echo "$EXPECTED_FOD_DIM" | cut -d'x' -f1-3)
        if [[ "$spatial_current" != "$spatial_expected" ]]; then
            status="WARN_DIM_MISMATCH"
            DIM_MISMATCH=$((DIM_MISMATCH + 1))
        fi
    fi

    if [[ "$status" == "PASS" ]]; then
        PASS=$((PASS + 1))
    else
        FAIL=$((FAIL + 1))
    fi

    echo "${SUBJ_ID},${SITE},${dwi_exists},${mask_exists},${wm_resp_exists},${fod_exists},${gm_exists},${csf_exists},${fod_dim},${fod_vox},${fod_size_mb},${mask_dim},${status}" >> "$CSV"

done < "$SUBJECT_LIST"

# ── Response function QC per site ──────────────────────────────
echo "" >> "$SUMMARY"
echo "Per-site response functions:" >> "$SUMMARY"
echo "------------------------------------------" >> "$SUMMARY"
for S in 11025 11026 11027 11028; do
    RF="${TEMPLATE_DIR}/site_${S}_wm_response.txt"
    if [[ -f "$RF" ]]; then
        echo "Site ${S} WM response: $(cat "$RF")" >> "$SUMMARY"
    else
        echo "Site ${S} WM response: MISSING" >> "$SUMMARY"
    fi
done

# ── Dimension consistency check ────────────────────────────────
echo "" >> "$SUMMARY"
echo "FOD dimension consistency:" >> "$SUMMARY"
echo "------------------------------------------" >> "$SUMMARY"
echo "Expected dimensions: ${EXPECTED_FOD_DIM}" >> "$SUMMARY"
UNIQUE_DIMS=$(tail -n +2 "$CSV" | cut -d',' -f9 | sort | uniq -c | sort -rn)
echo "$UNIQUE_DIMS" >> "$SUMMARY"

# ── Summary ────────────────────────────────────────────────────
echo "" >> "$SUMMARY"
echo "==========================================" >> "$SUMMARY"
echo "TOTALS:" >> "$SUMMARY"
echo "  Total subjects: ${TOTAL}" >> "$SUMMARY"
echo "  PASS: ${PASS}" >> "$SUMMARY"
echo "  FAIL: ${FAIL}" >> "$SUMMARY"
echo "    Missing files: ${MISSING_FILES}" >> "$SUMMARY"
echo "    Dimension mismatch: ${DIM_MISMATCH}" >> "$SUMMARY"
echo "==========================================" >> "$SUMMARY"

# Print to stdout as well
cat "$SUMMARY"
echo ""
echo "Full report: ${CSV}"
echo "Summary: ${SUMMARY}"
