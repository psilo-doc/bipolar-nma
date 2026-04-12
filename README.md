# Bipolar Disorder Network Meta-Analysis

Analysis scripts for a coordinate-based network mapping (CBNM) and activation likelihood estimation (ALE) meta-analysis of resting-state functional connectivity in bipolar disorder.

## Repository Structure

```
.
├── cbnm/                        # Coordinate-Based Network Mapping pipeline
│   ├── 01_parcellation/         # SLURM scripts for parcellation extraction
│   ├── 02_extract_zstats/       # Extract z-statistics from parcellations
│   ├── 03_merge_clinical/       # Merge with clinical metadata
│   ├── 04_meta_analysis/        # Network-level meta-analysis
│   └── run_pipeline_with_thal.sh
├── ale/                         # Activation Likelihood Estimation pipeline
│   ├── 01_run_all_ale_main_and_subgroups.sh  # Orchestrator
│   ├── 02_run_full_pipeline.py               # Post-ALE orchestrator
│   ├── run_ale_with_subgroups.py             # ALE execution
│   ├── summarize_ale_runs.py                 # Summarize results
│   ├── report_clusters.py                    # Cluster extraction
│   ├── report_clusters_all.py                # Batch cluster extraction
│   ├── extract_ale_to_atlas.py               # ROI extraction (HCP-MMP1)
│   ├── extract_ale_to_atlas_all_runs.py      # Batch ROI extraction
│   ├── extract_all_ale_to_atlas.sh           # Shell wrapper for extraction
│   ├── extract_convergent_regions_all.py     # Convergent region identification
│   └── nos_sensitivity_ale.py                # NOS quality sensitivity analysis
└── README.md
```

---

## CBNM Pipeline (`cbnm/`)

Seed-based connectivity analysis using 428 Human Connectome Project subjects. Extracts regional z-statistics, merges with clinical metadata, and performs network-level meta-analyses.

### Steps

1. **Parcellation** (`01_parcellation/`) — SLURM scripts for extracting regional z-statistics from randomise t-statistic maps using Yeo 7 networks, Glasser 360 parcels, and 12 subcortical regions. Four connectivity variants: absolute, positive, negative, signed.
2. **Extract Z-Statistics** (`02_extract_zstats/`) — Compiles parcellation outputs across studies into a single CSV. Uses thalamus-inclusive study variants where available (9 studies).
3. **Merge with Clinical Data** (`03_merge_clinical/`) — Joins z-statistics with clinical variables and Risk of Bias (Newcastle-Ottawa Scale) scores.
4. **Meta-Analysis** (`04_meta_analysis/`) — Hybrid parcel-level + network-level analysis with BD subtype comparisons, meta-regression, LOSO sensitivity, and NOS-weighted sensitivity.

### Usage

```bash
# Run full CBNM pipeline (all 4 connectivity variants)
cd cbnm && bash run_pipeline_with_thal.sh

# Or run individual steps
cd cbnm/04_meta_analysis && python3 cbnm_meta_v2_thal.py --input <csv> --outdir <dir> --loso --nos-sensitivity
```

### Requirements (CBNM)
- **HPC cluster**: SLURM, FSL 6.0.7+, FreeSurfer 7.4.1+
- **Local**: Python 3.8+, pandas, numpy, statsmodels, matplotlib, openpyxl

---

## ALE Pipeline (`ale/`)

Activation likelihood estimation meta-analysis of peak coordinates from 94 studies (648 foci) using NiMARE.

### Steps

1. **Run ALE** — Overall ALE + subgroup analyses (BD subtype, age stratification, mood state) via `01_run_all_ale_main_and_subgroups.sh`
2. **Post-processing** — Summarize runs, extract clusters, extract ROI-level convergence via `02_run_full_pipeline.py`
3. **NOS Sensitivity** — Weighted least-squares regression of modeled activation against Newcastle-Ottawa Scale scores via `nos_sensitivity_ale.py`

### Usage

```bash
# Run all ALE analyses (overall + subgroups)
cd ale && bash 01_run_all_ale_main_and_subgroups.sh

# Run post-ALE pipeline
cd ale && python3 02_run_full_pipeline.py --root <ale_results_dir>
```

### Requirements (ALE)
- Python 3.12+
- NiMARE 0.2.2+
- nibabel, nilearn, scipy, pandas, numpy

---

## Data

Input data files (clinical spreadsheets, coordinate CSVs, parcellation outputs, atlas files) are not included in this repository.

## Statistical Methods

- **CBNM**: Permutation testing (5,000 iterations) with TFCE correction; network-level inference via Yeo 7 parcellation
- **ALE**: Monte Carlo simulation (10,000 iterations), cluster-forming threshold P < .001 (uncorrected), cluster-level FWE correction at P < .05
- **Sensitivity**: Leave-one-study-out (LOSO) and Newcastle-Ottawa Scale (NOS) weighted analyses for both CBNM and ALE
