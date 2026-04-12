#!/bin/bash
#SBATCH --account=def-YOUR_ACCOUNT
#SBATCH --job-name=parcellation_neg
#SBATCH --output=/scratch/YOUR_USERNAME/logs/parcellation_neg_%j.out
#SBATCH --error=/scratch/YOUR_USERNAME/logs/parcellation_neg_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=04:00:00
#SBATCH --chdir=/scratch/YOUR_USERNAME

# Load Trillium modules
module load StdEnv/2023
module load fsl/6.0.7.7
module load freesurfer/7.4.1
export PATH=$FSLDIR/bin:$PATH

# Where your ROIs live
path=/scratch/YOUR_USERNAME/bipolar_network_meta_analysis/HCP_rsfc/SCA_ROIS

# List of studies (one per line)
study_file=$1

# Where your atlases live
export SUBJECTS_DIR=/scratch/YOUR_USERNAME/bipolar_network_meta_analysis/atlases

# Validate argument
if [[ ! -f "$study_file" ]]; then
  echo "❌ ERROR: Please provide a study list file"
  echo "Usage: sbatch parcellation_cluster_neg.sh study_list.txt"
  exit 1
fi

# Load study names
studies=$(cat "$study_file")

echo "🧠 Running NEGATIVE parcellation analysis (Z < 0 only, flipped to positive)..."

# 1) Make negative-only tstat maps (set positive values to 0, then flip sign)
echo "Step 1: Creating negative-only tstat maps (absolute value of negatives)..."
for study in $studies; do
  if [[ -f "$path/$study/${study}_randomise_tstat1.nii.gz" ]]; then
    # Upper threshold at 0 keeps only negative values, then multiply by -1 to make positive
    fslmaths "$path/$study/${study}_randomise_tstat1.nii.gz" \
             -uthr 0 -mul -1 "$path/$study/${study}_randomise_tstat1_neg.nii.gz"
    echo "  ✅ $study"
  else
    echo "  ⚠️  Skipping $study: tstat not found"
  fi
done

# 2) Convert to Z-stats
echo "Step 2: Converting to Z-stats..."
for study in $studies; do
  if [[ -f "$path/$study/${study}_randomise_tstat1_neg.nii.gz" ]]; then
    cd "$path/$study"
    fslmaths ${study}_randomise_tstat1_neg.nii.gz -mul 0 -add 1 allOnes_neg
    ttoz allOnes_neg ${study}_randomise_tstat1_neg.nii.gz 427 -zout zstats_neg
    echo "  ✅ $study"
  fi
done

# 3) Surface-based Glasser (360 parcels)
echo "Step 3: Surface projection (Glasser HCP-MMP1)..."
for study in $studies; do
  if [[ -f "$path/$study/zstats_neg.nii.gz" ]]; then
    mri_vol2surf --src "$path/$study/zstats_neg.nii.gz" \
                 --srcreg "$SUBJECTS_DIR/fsaverage/mri/transforms/reg.mni152.2mm.dat" \
                 --hemi lh --out "$path/$study/lh.zstats_neg.mgh" --cortex --noreshape
    mri_vol2surf --src "$path/$study/zstats_neg.nii.gz" \
                 --srcreg "$SUBJECTS_DIR/fsaverage/mri/transforms/reg.mni152.2mm.dat" \
                 --hemi rh --out "$path/$study/rh.zstats_neg.mgh" --cortex --noreshape

    mri_segstats --annot fsaverage lh HCP-MMP1 \
                 --i "$path/$study/lh.zstats_neg.mgh" \
                 --sum "$path/$study/lh.zstats_neg.sum" \
                 --avgwf "$path/$study/lh.zstats_neg.txt" --excludeid 0

    mri_segstats --annot fsaverage rh HCP-MMP1 \
                 --i "$path/$study/rh.zstats_neg.mgh" \
                 --sum "$path/$study/rh.zstats_neg.sum" \
                 --avgwf "$path/$study/rh.zstats_neg.txt" --excludeid 0
    echo "  ✅ $study (Glasser)"
  fi
done

# 4) Surface-based Yeo7 networks
echo "Step 4: Surface projection (Yeo7 networks)..."
for study in $studies; do
  if [[ -f "$path/$study/lh.zstats_neg.mgh" ]]; then
    mri_segstats --annot fsaverage lh Yeo2011_7Networks_N1000 \
                 --i "$path/$study/lh.zstats_neg.mgh" \
                 --sum "$path/$study/lh.Yeo7stats_neg.sum" \
                 --avgwf "$path/$study/lh.Yeo7stats_neg.txt" --excludeid 0
    mri_segstats --annot fsaverage rh Yeo2011_7Networks_N1000 \
                 --i "$path/$study/rh.zstats_neg.mgh" \
                 --sum "$path/$study/rh.Yeo7stats_neg.sum" \
                 --avgwf "$path/$study/rh.Yeo7stats_neg.txt" --excludeid 0
    echo "  ✅ $study (Yeo7)"
  fi
done

# 5) Subcortical volumetric
echo "Step 5: Subcortical extraction..."
for study in $studies; do
  if [[ -f "$path/$study/zstats_neg.nii.gz" ]]; then
    mri_segstats --i "$path/$study/zstats_neg.nii.gz" \
                 --seg "$SUBJECTS_DIR/subcort-atlas.nii.gz" \
                 --sum "$path/$study/sub.cortical_neg.sum" \
                 --avgwf "$path/$study/sub.cortical_neg.txt" --excludeid 0
    echo "  ✅ $study (subcortical)"
  fi
done

echo "✅ Region-level NEGATIVE Z extraction complete."
