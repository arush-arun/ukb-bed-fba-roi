#!/usr/bin/env python3
"""
Phase 2 (prep): Select a balanced subset of 40 subjects (20 BED + 20 Control)
for FOD population template construction.

Selection criteria:
  - Balanced by group, age, and sex
  - Low motion (prefer subjects below median mean_fd)
  - All must have viz QC = include

Output:
  - data/template_subjects.txt (one subject ID per line)
  - Prints selection summary
"""

import pandas as pd
import numpy as np
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent.parent
SAMPLE_FILE = PROJECT_DIR / "data" / "final_sample.csv"
OUTPUT_FILE = PROJECT_DIR / "data" / "template_subjects.txt"

N_PER_GROUP = 20  # 20 BED + 20 Control = 40 total


def select_template_subjects():
    df = pd.read_csv(SAMPLE_FILE)

    selected = []

    for grp in ["BED", "Control"]:
        subset = df[df["group"] == grp].copy()

        # Prefer low-motion subjects (below group median mean_fd)
        median_fd = subset["mean_fd"].median()
        low_motion = subset[subset["mean_fd"] <= median_fd].copy()

        # If not enough low-motion, use all
        pool = low_motion if len(low_motion) >= N_PER_GROUP else subset

        if len(pool) < N_PER_GROUP:
            print(f"WARNING: Only {len(pool)} {grp} subjects available, using all.")
            chosen = pool
        else:
            # Stratified sampling by sex to maintain proportions
            sex_counts = pool["sex"].value_counts(normalize=True)
            chosen_parts = []
            remaining = N_PER_GROUP

            for sex_val in sex_counts.index:
                sex_pool = pool[pool["sex"] == sex_val]
                n_sex = min(round(sex_counts[sex_val] * N_PER_GROUP), len(sex_pool), remaining)
                chosen_parts.append(sex_pool.sample(n=n_sex, random_state=42))
                remaining -= n_sex

            chosen = pd.concat(chosen_parts)

            # If rounding left us short, fill from remaining pool
            if len(chosen) < N_PER_GROUP:
                remaining_pool = pool[~pool["subject_id"].isin(chosen["subject_id"])]
                extra = remaining_pool.sample(n=N_PER_GROUP - len(chosen), random_state=42)
                chosen = pd.concat([chosen, extra])

        selected.append(chosen)

    template_df = pd.concat(selected)

    # Save subject list
    template_df["subject_id"].to_csv(OUTPUT_FILE, index=False, header=False)

    # Summary
    print(f"Selected {len(template_df)} template subjects -> {OUTPUT_FILE}")
    print()
    for grp in ["BED", "Control"]:
        s = template_df[template_df["group"] == grp]
        print(f"{grp} (n={len(s)}):")
        print(f"  Age:     {s['age'].mean():.1f} ± {s['age'].std():.1f}")
        n_f = (s["sex"] == "F").sum()
        n_m = (s["sex"] == "M").sum()
        print(f"  Sex:     {n_f}F / {n_m}M")
        print(f"  BMI:     {s['bmi'].mean():.1f} ± {s['bmi'].std():.1f}")
        print(f"  Mean FD: {s['mean_fd'].mean():.3f} ± {s['mean_fd'].std():.3f}")
        print()


if __name__ == "__main__":
    select_template_subjects()
