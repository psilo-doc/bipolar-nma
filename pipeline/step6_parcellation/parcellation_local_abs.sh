#!/bin/bash
# ============================================================================
# Local Mac parcellation — absolute z-stats
# Identical logic to parcellation_cluster_abs.sh, adapted for local paths
# ============================================================================

export FSLDIR=/usr/local/fsl
export PATH=$FSLDIR/bin:$PATH
export FSLOUTPUTTYPE=NIFTI_GZ
export DYLD_LIBRARY_PATH=/opt/homebrew/opt/gcc/lib/gcc/current

export FREESURFER_HOME=/Applications/freesurfer/7.4.1
source $FREESURFER_HOME/SetUpFreeSurfer.sh

# Where your ROIs live
path=${PROJECT_ROOT}/00_raw_data/SCA_ROIS

# Where your atlases live
export SUBJECTS_DIR=${PROJECT_ROOT}/00_raw_data/atlases/cluster_atlases

# List of studies (one per line)
study_file=$1

if [[ ! -f "$study_file" ]]; then
  echo "ERROR: Please provide a study list file"
  echo "Usage: bash parcellation_local_abs.sh study_list.txt"
  exit 1
fi

studies=$(cat "$study_file")

echo "Running local parcellation analysis..."

# 1) Make absolute tstat maps
echo "Step 1: Creating absolute tstat maps..."
for study in $studies; do
  if [[ -f "$path/$study/${study}_randomise_tstat1.nii.gz" ]]; then
    fslmaths "$path/$study/${study}_randomise_tstat1.nii.gz" \
             -abs "$path/$study/${study}_randomise_tstat1_abs.nii.gz"
    echo "  OK $study"
  else
    echo "  SKIP $study: tstat not found"
  fi
done

# 2) Convert to Z-stats
echo "Step 2: Converting to Z-stats..."
for study in $studies; do
  if [[ -f "$path/$study/${study}_randomise_tstat1_abs.nii.gz" ]]; then
    cd "$path/$study"
    fslmaths ${study}_randomise_tstat1_abs.nii.gz -mul 0 -add 1 allOnes
    ttoz allOnes ${study}_randomise_tstat1_abs.nii.gz 427 -zout zstats
    echo "  OK $study"
  fi
done

# 3) Surface-based Glasser (360 parcels)
echo "Step 3: Surface projection (Glasser HCP-MMP1)..."
for study in $studies; do
  if [[ -f "$path/$study/zstats.nii.gz" ]]; then
    mri_vol2surf --src "$path/$study/zstats.nii.gz" \
                 --srcreg "$SUBJECTS_DIR/fsaverage/mri/transforms/reg.mni152.2mm.dat" \
                 --hemi lh --out "$path/$study/lh.zstats.mgh" --cortex --noreshape
    mri_vol2surf --src "$path/$study/zstats.nii.gz" \
                 --srcreg "$SUBJECTS_DIR/fsaverage/mri/transforms/reg.mni152.2mm.dat" \
                 --hemi rh --out "$path/$study/rh.zstats.mgh" --cortex --noreshape

    mri_segstats --annot fsaverage lh HCP-MMP1 \
                 --i "$path/$study/lh.zstats.mgh" \
                 --sum "$path/$study/lh.zstats.sum" \
                 --avgwf "$path/$study/lh.zstats.txt" --excludeid 0

    mri_segstats --annot fsaverage rh HCP-MMP1 \
                 --i "$path/$study/rh.zstats.mgh" \
                 --sum "$path/$study/rh.zstats.sum" \
                 --avgwf "$path/$study/rh.zstats.txt" --excludeid 0
    echo "  OK $study (Glasser)"
  fi
done

# 4) Surface-based Yeo7 networks
echo "Step 4: Surface projection (Yeo7 networks)..."
for study in $studies; do
  if [[ -f "$path/$study/lh.zstats.mgh" ]]; then
    mri_segstats --annot fsaverage lh Yeo2011_7Networks_N1000 \
                 --i "$path/$study/lh.zstats.mgh" \
                 --sum "$path/$study/lh.Yeo7stats.sum" \
                 --avgwf "$path/$study/lh.Yeo7stats.txt" --excludeid 0
    mri_segstats --annot fsaverage rh Yeo2011_7Networks_N1000 \
                 --i "$path/$study/rh.zstats.mgh" \
                 --sum "$path/$study/rh.Yeo7stats.sum" \
                 --avgwf "$path/$study/rh.Yeo7stats.txt" --excludeid 0
    echo "  OK $study (Yeo7)"
  fi
done

# 5) Subcortical volumetric
echo "Step 5: Subcortical extraction..."
for study in $studies; do
  if [[ -f "$path/$study/zstats.nii.gz" ]]; then
    mri_segstats --i "$path/$study/zstats.nii.gz" \
                 --seg "$SUBJECTS_DIR/subcort-atlas.nii.gz" \
                 --sum "$path/$study/sub.cortical.sum" \
                 --avgwf "$path/$study/sub.cortical.txt" --excludeid 0
    echo "  OK $study (subcortical)"
  fi
done

echo "Done! Region-level absolute Z extraction complete."
