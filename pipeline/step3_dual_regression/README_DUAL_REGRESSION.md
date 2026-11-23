# Step 3: Dual Regression on SciNet

## Overview

This step runs dual regression on the HCP resting-state data using study-specific peak masks as seeds. This is done on the SciNet/Niagara cluster.

## Files

1. **submit_script.sh** - SLURM template for cluster submission
2. **create_submit_scripts.sh** - Mac script to create submit scripts for all studies

## Workflow

### Step 1: Generate peak masks (on Mac)
Make sure you've completed Step 2 (CT extraction) with your preferred method:
- `02_peak_outputs/ct_studies/centroid_8mm_spheres/` (FINAL ANALYSIS — 8-mm DK-centroid spheres; see README_pipeline.md)
- `02_peak_outputs/ct_studies/full_parcels/` (for comparison)
- `02_peak_outputs/ale_studies/` (coordinate-based studies)

### Step 2: Create submit scripts (on Mac)
```bash
cd ${RESEARCH_DIR}/bipolar_network_meta_analysis/01_scripts/step3_dual_regression
chmod +x create_submit_scripts.sh
./create_submit_scripts.sh
```

This creates a `scinet_SCAsubmit.sh` file inside each study folder.

### Step 3: Upload to cluster
```bash
# Upload CT centroid studies (main analysis)
cd ${RESEARCH_DIR}/bipolar_network_meta_analysis/02_peak_outputs/ct_studies/centroid_8mm_spheres
scp -rv ./*/ USERNAME@niagara.scinet.utoronto.ca:/scratch/<allocation>/USERNAME/bipolar_network_meta_analysis/HCP_rsfc/SCA_ROIS

# Upload ALE studies
cd ${RESEARCH_DIR}/bipolar_network_meta_analysis/02_peak_outputs/ale_studies
scp -rv ./*/ USERNAME@niagara.scinet.utoronto.ca:/scratch/<allocation>/USERNAME/bipolar_network_meta_analysis/HCP_rsfc/SCA_ROIS
```

### Step 4: Submit jobs (on cluster)
```bash
# SSH to cluster
ssh USERNAME@niagara.scinet.utoronto.ca

# Navigate to ROI directory
cd /scratch/<allocation>/USERNAME/bipolar_network_meta_analysis/HCP_rsfc/SCA_ROIS

# Make sure subjects.txt exists
ls ../subjects.txt

# Submit all studies
for i in $(ls -d */); do
    sbatch ./${i}scinet_SCAsubmit.sh
done

# Check job status
squeue -u USERNAME
```

## Directory Structure on Cluster

```
/scratch/<allocation>/USERNAME/bipolar_network_meta_analysis/
├── HCP_rsfc/
│   ├── subjects.txt                    # List of HCP subject IDs
│   ├── SCA_ROIS/                       # Study peak masks
│   │   ├── Abe_2016_BD1/
│   │   │   ├── all_peaks.nii.gz
│   │   │   └── scinet_SCAsubmit.sh
│   │   ├── Abe_2016_BD2/
│   │   └── ...
│   └── [SUBJECT_ID]/                   # Output for each HCP subject
│       └── SCA_[STUDY_NAME]/
│           ├── dr_stage1_*.nii.gz
│           └── dr_stage2_*.nii.gz
└── logs/                               # SLURM output logs
```

## Key Paths in submit_script.sh

| Variable | Path | Description |
|----------|------|-------------|
| SUBJECTS | `/scratch/<allocation>/USERNAME/bipolar_network_meta_analysis/HCP_rsfc/subjects.txt` | HCP subject list |
| OUTPUT_DIR | `${SCRATCH}/bipolar_network_meta_analysis/HCP_rsfc/${ID}/SCA_STUDYNAME` | Where results go |
| INPUT_DIR | `/scratch/USERNAME/HCP_fMRI/$ID/...` | HCP resting-state data |
| SEED_DIR | `/scratch/<allocation>/USERNAME/bipolar_network_meta_analysis/HCP_rsfc/SCA_ROIS/STUDYNAME` | Study peak masks |

## SLURM Settings

- **Nodes**: 4
- **CPUs per node**: 80
- **Time**: 55 minutes
- **Parallel jobs**: 20 per node

Adjust these if needed based on cluster availability and study size.

## Troubleshooting

### Job fails immediately
- Check log files in `/scratch/<allocation>/USERNAME/logs/`
- Verify subjects.txt exists and has content
- Check all_peaks.nii.gz exists in study folder

### "File not found" errors
- Verify paths in submit_script.sh
- Check HCP data location hasn't changed
- Ensure study folders were uploaded correctly

### Jobs timeout
- Increase `--time` in SBATCH header
- Reduce number of subjects per node

## Comparison Analysis

To compare CT methods, run dual regression for:
1. **CT centroid** (main analysis) → `SCA_ROIS/`
2. **CT full parcels** (sensitivity) → `SCA_ROIS_fullparcels/`
3. **ALE studies** → same `SCA_ROIS/`

Then extract network z-scores from each and compare.

