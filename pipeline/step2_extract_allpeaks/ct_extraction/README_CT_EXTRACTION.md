# CT Peak Extraction Methods

## Overview

This directory contains scripts for extracting peak masks from cortical thickness (CT) studies. Two methods are provided:

1. **Full Parcels** (original): Uses entire DK atlas regions (~14,000 mm³)
2. **Centroids + 4mm Spheres** (new): Uses 4mm spheres around region centroids (~268 mm³)

## Why Two Methods?

### The Problem
- CT studies using full parcels have 50× larger spatial extent than coordinate studies
- This confounds comparisons between modalities
- Sensitivity analysis showed: Visual network z=6.01 (CT) vs 2.77 (ALE)

### The Solutions

**Method 1: Full Parcels**
- Extracts entire DK atlas regions
- Use for: Comparison, understanding the magnitude of spatial extent effect
- Volume: ~14,000 mm³ per region

**Method 2: Centroid + 4mm Spheres** (RECOMMENDED)
- Extracts centroid (center of mass) of each DK region
- Creates 4mm sphere around centroid
- Makes CT studies spatially comparable to coordinate studies
- Volume: ~268 mm³ per region

## Scripts

### 1. extract_ct_full_parcels.R
Extracts entire DK parcels (original method).

**Input**: `00_raw_data/literature/ct_studies/ct_regions.csv`
**Output**: `02_peak_outputs/ct_studies/full_parcels/[study]/all_peaks.nii.gz`

**Usage**:
```bash
cd 01_scripts/extract_ct_peaks
Rscript extract_ct_full_parcels.R
```

**Time**: ~5-10 minutes

### 2. extract_ct_centroids.R
Extracts centroids and creates 4mm spheres (recommended method).

**Input**: `00_raw_data/literature/ct_studies/ct_regions.csv`
**Output**: `02_peak_outputs/ct_studies/centroid_4mm_spheres/[study]/all_peaks.nii.gz`

**Usage**:
```bash
cd 01_scripts/extract_ct_peaks
Rscript extract_ct_centroids.R
```

**Time**: ~10-15 minutes (slower because of centroid calculations)

## Atlas Coverage

### Cortical Regions
This implementation uses **Full DK atlas (35 labels per hemisphere)**:
- Includes: bankssts, frontal pole, temporal pole (labels 1001, 1032, 1033 and right equivalents)
- Why: Your atlas file contains these labels, and 5 studies (15%) report findings in these regions

**DKT protocol (31 labels)** removes these regions as less reliable, but for meta-analysis we prioritize completeness.

### Subcortical Regions

**CRITICAL NOTE - Two Different Labeling Schemes:**

The two methods use different atlases with different label numbers:

**Full Parcels Method (extract_ct_full_parcels.R):**
- Uses labels 1-10 for subcortical structures:
  - 1 = left accumbens, 2 = left amygdala, 3 = left caudate
  - 4 = left hippocampus, 5 = left putamen
  - 6 = right accumbens, 7 = right amygdala, 8 = right caudate
  - 9 = right hippocampus, 10 = right putamen

**Centroid Method (extract_ct_centroids.R):**
- Uses labels 11-58 for subcortical structures:
  - 11 = left caudate, 12 = left putamen
  - 17 = left hippocampus, 18 = left amygdala, 26 = left accumbens
  - 50 = right caudate, 51 = right putamen
  - 53 = right hippocampus, 54 = right amygdala, 58 = right accumbens
  - **Excluded**: Pallidum (13, 52) and thalamus (10, 49)

**Ventricles**: Not gray matter structures, excluded from both methods

⚠️ **DO NOT change these label numbers** - they match the specific atlas files used by each method.

## Output Structure

### Full Parcels Method
```
02_peak_outputs/ct_studies/full_parcels/
├── [study_name]/
│   ├── all_peaks.nii.gz          # Combined mask (full parcels)
│   ├── aparcinMNI152.nii.gz      # Atlas copy
│   ├── left_*.nii.gz             # Individual parcels
│   ├── right_*.nii.gz            # Individual parcels
│   └── unmatched_regions.txt     # Any issues
└── summary_report_full_parcels.csv
```

### Centroid Method
```
02_peak_outputs/ct_studies/centroid_4mm_spheres/
├── documentation/
│   ├── dk_atlas_centroids.csv    # Centroid lookup table
│   └── summary_report.csv        # Processing summary
└── [study_name]/
    ├── all_peaks.nii.gz          # Combined mask (4mm spheres)
    ├── centroids.csv             # Study-specific centroids
    └── unmatched_regions.txt     # Any issues
```

## Quality Control

After running either/both methods:

```bash
# Check how many studies processed
ls -d 02_peak_outputs/ct_studies/*/[study_name]/ | wc -l

# Review summaries
cat 02_peak_outputs/ct_studies/full_parcels/summary_report_full_parcels.csv
cat 02_peak_outputs/ct_studies/centroid_4mm_spheres/documentation/summary_report.csv

# Check for unmatched regions
find 02_peak_outputs/ct_studies -name "unmatched_regions.txt"

# Visually inspect a few
fsleyes 02_peak_outputs/ct_studies/centroid_4mm_spheres/Abe_2016_BD1/all_peaks.nii.gz &
```

## Comparison

After running both methods, compare:

```bash
cd 01_scripts/extract_ct_peaks
Rscript compare_ct_methods.R
```

This generates:
- `03_quality_control/ct_method_comparison.csv`
- Side-by-side comparison of matched regions
- Volume estimates for each method

## Which Method to Use?

**For final analysis**: Use **centroid + 4mm spheres** (Method 2)
- Makes CT and ALE studies comparable
- More defensible methodologically
- Eliminates spatial extent confound

**For sensitivity analysis**: Run **both methods**
- Shows impact of spatial extent standardization
- Demonstrates robustness of findings
- Strengthens manuscript

## Expected Results

After using centroid method:
- CT effect sizes should **decrease**
- CT and ALE effect sizes should **converge**
- Any remaining differences reflect biology, not methods

If CT still shows stronger effects after centroid correction:
- Suggests genuine methodological difference
- Different sensitivity of CT vs VBM
- Can be discussed in limitations

## Troubleshooting

**Problem**: Many unmatched regions
**Solution**: Check region names in `ct_regions.csv` match DK naming conventions

**Problem**: Empty all_peaks.nii.gz
**Solution**: No regions matched - verify atlas file and region names

**Problem**: FSL command not found
**Solution**: Check FSL is installed: `which fsl`

## References

- **DK Atlas**: Desikan et al. (2006). NeuroImage, 31(3), 968-980.
- **DKT Protocol**: Klein & Tourville (2012). Frontiers in Neuroscience, 6, 171.
- **Precedent**: Am J Psychiatry 2021;178(12):1119–1128.

