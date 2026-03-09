# ROI-Focused Fixel-Based Analysis of White Matter in Binge Eating Disorder

ROI-focused Fixel-Based Analysis (FBA) pipeline examining white matter microstructure differences between individuals with binge eating disorder (BED) and healthy controls using UK Biobank diffusion MRI data.

## Research Aims

1. **Categorical Group Comparison** — Do BED individuals show altered fibre density (FD), fibre cross-section (FC), and FDC in reward and inhibitory control white matter tracts?
2. **Dimensional Severity Analysis** — Is binge eating severity associated with graded white matter differences across the full sample?
3. **Reward–Control Imbalance** — Does the balance between reward and control tract integrity predict BED status and severity (dual-process model)?

## Tracts of Interest

| Tract | System | Role |
|-------|--------|------|
| Uncinate fasciculus | Reward | Emotion-reward integration |
| Anterior thalamic radiation | Reward | Reward relay |
| Cingulum (ventral) | Reward/Emotion | Emotional context |
| SLF III | Control | Response inhibition |
| Cingulum (dorsal) | Control | Conflict monitoring |
| Fornix | Homeostatic | Appetite regulation |
| CST / Optic radiation | Negative control | Specificity testing |

## Pipeline

| Phase | Script | Description |
|-------|--------|-------------|
| 0 | `scripts/00_finalise_sample.py` | Merge viz QC + cohort data → `data/final_sample.csv` |
| 1 | `scripts/01_dwi_to_fod.slurm` | Response estimation (per-site), MSMT-CSD, mtnormalise |
| 1-QC | `scripts/01_qc_fod.sh` | Validate FOD outputs (dimensions, file existence) |
| 2 | `scripts/02_select_template_subjects.py` | Select 40 balanced subjects for template |
| 2 | `scripts/02_build_template.sh` | Build FOD population template |
| 2 | `scripts/02b_register_to_template.sh` | Register all subjects + compute template mask |
| 3 | *TBD* | Fixel metric computation (FD, FC, FDC) |
| 4 | *TBD* | ROI definition (TractSeg) + fixel extraction |
| 5 | *TBD* | Statistical analysis (Aims 1–3) |
| 6 | *TBD* | Visualisation and figures |

## Sample

- **337 subjects** (110 BED, 227 controls) after visual QC
- UK Biobank 2-shell diffusion: b=1000/2000 s/mm², 50 dirs/shell, 1.25mm isotropic (QSIPrep output)
- 4 imaging sites: Cheadle (157), Reading (75), Newcastle (75), Bristol (30)
- Per-site response function averaging for CSD

## Tools

- **MRtrix3** (3.0.8) — CSD, FBA, population template
- **QSIPrep** — Diffusion preprocessing (completed)
- **TractSeg** — Tract segmentation (Phase 4)
- **Python** — Sample definition, metric extraction, statistics

## HPC

Scripts are designed for [Bunya](https://rcc.uq.edu.au/bunya) (UQ HPC) using SLURM array jobs with Neurodesk containers.

```bash
# Phase 1 example
sbatch --array=1-337 scripts/01_dwi_to_fod.slurm response
sbatch scripts/01_dwi_to_fod.slurm average_response
sbatch --array=1-337 scripts/01_dwi_to_fod.slurm fod
```

## Directory Structure

```
project_ukb_roi_FBA/
├── scripts/          # Analysis pipeline scripts
├── data/             # Sample lists, QC reports, site info
├── docs/             # Background literature, design document
└── results/          # Analysis outputs (to be populated)
```
