#!/usr/bin/env python3
"""
Phase 0: Finalise sample for ROI-focused FBA analysis.

Merges visual QC decisions with matched cohort phenotype data to produce
data/final_sample.csv — the master file for all downstream analyses.

Input files:
  - data/qc_reports/old_qsiprep_combined_qc_metrics.csv  (viz QC: 'Final decision' column)
  - scripts_updated/matched_propensity_score_matching_22092025.csv  (cohort + phenotype)

Output:
  - data/final_sample.csv
  - Prints demographics summary table
"""

import pandas as pd
import numpy as np
from pathlib import Path

# ── Paths ──────────────────────────────────────────────────────────────────────
PROJECT_DIR = Path(__file__).resolve().parent.parent
SCRIPTS_UPDATED = PROJECT_DIR.parent / "scripts_updated"

QC_FILE = PROJECT_DIR / "data" / "qc_reports" / "old_qsiprep_combined_qc_metrics.csv"
COHORT_FILE = SCRIPTS_UPDATED / "matched_propensity_score_matching_22092025.csv"
OUTPUT_FILE = PROJECT_DIR / "data" / "final_sample.csv"

# ── UK Biobank field mappings ──────────────────────────────────────────────────
# Demographics
COL_EID = "participant.eid"
COL_AGE = "participant.p21003_i2"       # Age at imaging assessment
COL_SEX = "participant.p31"             # 0=female, 1=male
COL_BMI = "participant.p21001_i2"       # BMI
COL_AGE_RECRUIT = "participant.p21022"  # Age at recruitment
COL_WEIGHT = "participant.p21002_i2"    # Weight (kg)

# Binge eating severity (for Aim 2 dimensional analysis)
COL_BINGE_RECURRENT = "participant.p29132"   # Recurrent binge eating (1=weekly+, 2=occasionally)
COL_BINGE_DURATION = "participant.p29133"    # Longest duration of weekly binge eating
COL_BINGE_NO_CONTROL = "participant.p29135"  # Frequency of no control (0=weekly 3+ months)
COL_BINGE_DISTRESS = "participant.p29137"    # Distress about binge eating (1=yes)
COL_BINGE_AGE_FIRST = "participant.p29138"   # Age first regular binge eating
COL_BINGE_AGE_LAST = "participant.p29139"    # Age last regular binge eating

# Mental health
COL_MH_CONDITIONS = "participant.p29000"     # Mental health conditions list
COL_MOOD_PROBLEMS = "participant.p28726"     # Current mood/anxiety/emotion problems
COL_MOOD_SWINGS = "participant.p1920_i2"     # Mood swings
COL_NEUROTICISM = "participant.p20127_i0"    # Neuroticism score

# Group assignment
COL_GROUP = "Group"


def load_and_merge():
    """Load QC and cohort data, merge on participant ID."""
    qc = pd.read_csv(QC_FILE)
    cohort = pd.read_csv(COHORT_FILE)

    # Filter to viz QC include
    qc_include = qc[qc["Final decision"] == "include"][
        ["participant_id", "Final decision", "mean_fd", "max_fd",
         "raw_neighbor_corr", "t1_dice_distance", "overall_qc",
         "final_qc_decision", "new_exclude_reason"]
    ].copy()

    print(f"QC total: {len(qc)}")
    print(f"QC include (viz): {len(qc_include)}")
    print(f"QC exclude (viz): {(qc['Final decision'] == 'exclude').sum()}")
    print()

    # Merge
    merged = qc_include.merge(
        cohort,
        left_on="participant_id",
        right_on=COL_EID,
        how="inner"
    )
    print(f"Merged (QC include ∩ cohort): {len(merged)}")
    return merged


def build_final_sample(merged):
    """Extract and rename columns for the final sample CSV."""
    # Map Group to analysis labels
    group_map = {"Filtered": "BED", "Control_Pool": "Control"}
    merged["group"] = merged[COL_GROUP].map(group_map)

    # Build output dataframe
    final = pd.DataFrame({
        "subject_id": merged["participant_id"],
        "group": merged["group"],
        "age": merged[COL_AGE],
        "sex": merged[COL_SEX].map({0: "F", 1: "M"}),
        "sex_numeric": merged[COL_SEX],
        "bmi": merged[COL_BMI],
        "weight_kg": merged[COL_WEIGHT],
        "mean_fd": merged["mean_fd"],
        "max_fd": merged["max_fd"],
        # Binge eating severity measures (Aim 2)
        "binge_recurrent": merged[COL_BINGE_RECURRENT],
        "binge_duration": merged[COL_BINGE_DURATION],
        "binge_no_control": merged[COL_BINGE_NO_CONTROL],
        "binge_distress": merged[COL_BINGE_DISTRESS],
        "binge_age_first": merged[COL_BINGE_AGE_FIRST],
        "binge_age_last": merged[COL_BINGE_AGE_LAST],
        # Mental health
        "mood_problems": merged[COL_MOOD_PROBLEMS],
        "mood_swings": merged[COL_MOOD_SWINGS],
        "neuroticism": merged[COL_NEUROTICISM],
        # QC metadata
        "viz_qc": merged["Final decision"],
        "auto_qc": merged["final_qc_decision"],
        "qc_note": merged["new_exclude_reason"],
    })

    return final


def print_demographics(final):
    """Print demographics summary table."""
    print("\n" + "=" * 70)
    print("FINAL SAMPLE DEMOGRAPHICS")
    print("=" * 70)

    for grp in ["BED", "Control"]:
        subset = final[final["group"] == grp]
        print(f"\n{grp} (n={len(subset)})")
        print("-" * 40)

        # Age
        print(f"  Age:  {subset['age'].mean():.1f} ± {subset['age'].std():.1f} "
              f"(range: {subset['age'].min():.0f}–{subset['age'].max():.0f})")

        # Sex
        n_f = (subset["sex"] == "F").sum()
        n_m = (subset["sex"] == "M").sum()
        print(f"  Sex:  {n_f} F ({100*n_f/len(subset):.1f}%), "
              f"{n_m} M ({100*n_m/len(subset):.1f}%)")

        # BMI
        bmi = subset["bmi"].dropna()
        print(f"  BMI:  {bmi.mean():.1f} ± {bmi.std():.1f} "
              f"(range: {bmi.min():.1f}–{bmi.max():.1f})")

        # Motion
        fd = subset["mean_fd"].dropna()
        print(f"  Mean FD: {fd.mean():.3f} ± {fd.std():.3f}")

    # Group comparison
    bed = final[final["group"] == "BED"]
    ctrl = final[final["group"] == "Control"]
    print(f"\n{'Ratio':>10}: 1:{len(ctrl)/len(bed):.1f} (BED:Control)")

    # Binge severity availability (BED group)
    print(f"\nBinge severity data availability (BED group, n={len(bed)}):")
    for col in ["binge_recurrent", "binge_duration", "binge_no_control",
                "binge_distress", "binge_age_first", "binge_age_last"]:
        n_valid = bed[col].notna().sum()
        print(f"  {col}: {n_valid}/{len(bed)} ({100*n_valid/len(bed):.0f}%)")


def main():
    merged = load_and_merge()
    final = build_final_sample(merged)

    # Save
    OUTPUT_FILE.parent.mkdir(parents=True, exist_ok=True)
    final.to_csv(OUTPUT_FILE, index=False)
    print(f"\nSaved final sample to: {OUTPUT_FILE}")

    print_demographics(final)

    print(f"\n{'=' * 70}")
    print(f"TOTAL: {len(final)} subjects ready for FBA pipeline")
    print(f"{'=' * 70}")


if __name__ == "__main__":
    main()
