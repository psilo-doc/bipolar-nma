# Bipolar Disorder Coordinate-Based Network Meta-Analysis (CBNM)

Analysis scripts for a coordinate-based network mapping meta-analysis of resting-state functional connectivity in bipolar disorder.

## Overview

This pipeline extracts regional z-statistics from seed-based connectivity analyses (run on 428 HCP subjects), merges them with clinical metadata, and performs network-level meta-analyses across studies. Thalamus-aware variants are used where available (9 studies with thalamus-specific seeds).

## Pipeline Steps

### 1. Parcellation (`01_parcellation/`)
SLURM scripts for extracting regional z-statistics from randomise t-statistic maps using standard parcellations (Yeo 7 networks, Glasser 360 parcels, 12 subcortical regions). Four connectivity variants:
- **abs** — absolute value of t-statistics
- **pos** — positive connectivity only
- **neg** — negative connectivity only
- **signed** — signed (directional) values

Requires: FSL 6.0.7, FreeSurfer 7.4.1, SciNet/Trillium HPC cluster.

### 2. Extract Z-Statistics (`02_extract_zstats/`)
Reads parcellation output from all studies and compiles into a single CSV. Replaces original studies with thalamus-inclusive versions where available.

### 3. Merge with Clinical Data (`03_merge_clinical/`)
Joins z-statistics with clinical variables (diagnosis subtype, medication, illness duration, etc.) and Risk of Bias (Newcastle-Ottawa Scale) scores.

### 4. Meta-Analysis (`04_meta_analysis/`)
- **`cbnm_meta_v2_thal.py`** — Main CBNM meta-analysis. Hybrid parcel-level + network-level analysis with BD subtype comparisons, meta-regression, leave-one-study-out (LOSO) sensitivity, and NOS-weighted sensitivity analyses.
- **`make_directional_convergence_figure.py`** — Creates a 2-panel publication figure showing directional convergence of network-level results.

### Orchestrator
**`run_pipeline_with_thal.sh`** runs steps 2-4 sequentially for all four connectivity variants (combined, pos, neg, signed).

```bash
bash run_pipeline_with_thal.sh
```

## Requirements

### HPC Cluster (Step 1)
- SLURM scheduler
- FSL 6.0.7+
- FreeSurfer 7.4.1+
- Yeo 7-network atlas, Glasser 360-parcel atlas, subcortical atlas

### Local (Steps 2-4)
- Python 3.8+
- pandas
- numpy
- statsmodels
- matplotlib
- openpyxl

## Data

Input data files (clinical spreadsheets, parcellation outputs, atlas files) are not included in this repository.

## Usage

1. Run parcellation scripts on HPC cluster (step 1) to generate per-study regional z-statistics
2. Transfer results to local machine
3. Run the orchestrator:

```bash
bash run_pipeline_with_thal.sh
```

Or run individual steps:

```bash
cd 02_extract_zstats && python3 extract_parcel_zstats_with_thal.py
cd 03_merge_clinical && python3 merge_zstats_with_clinical_with_thal.py
cd 04_meta_analysis && python3 cbnm_meta_v2_thal.py --input <csv> --outdir <dir> --loso --nos-sensitivity
```
