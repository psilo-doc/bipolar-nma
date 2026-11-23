#!/bin/bash
# ============================================================================
# Local Mac parcellation — directional z-stats for 2 _thal studies
# that are missing pos/neg/signed extraction
# Studies: rimol_2010_thal, Li_2023_thal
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

studies="rimol_2010_thal Li_2023_thal"

for direction in pos neg; do
  echo "========================================"
  echo "Processing direction: $direction"
  echo "========================================"

  if [ "$direction" = "pos" ]; then
    thr_flag="-thr 0"
  else
    thr_flag="-uthr 0 -abs"
  fi

  # 1) Make directional tstat maps
  echo "Step 1: Creating ${direction}-only tstat maps..."
  for study in $studies; do
    if [[ -f "$path/$study/${study}_randomise_tstat1.nii.gz" ]]; then
      fslmaths "$path/$study/${study}_randomise_tstat1.nii.gz" \
               $thr_flag "$path/$study/${study}_randomise_tstat1_${direction}.nii.gz"
      echo "  OK $study"
    else
      echo "  SKIP $study: tstat not found"
    fi
  done

  # 2) Convert to Z-stats
  echo "Step 2: Converting to Z-stats..."
  for study in $studies; do
    if [[ -f "$path/$study/${study}_randomise_tstat1_${direction}.nii.gz" ]]; then
      cd "$path/$study"
      fslmaths ${study}_randomise_tstat1_${direction}.nii.gz -mul 0 -add 1 allOnes_${direction}
      ttoz allOnes_${direction} ${study}_randomise_tstat1_${direction}.nii.gz 427 -zout zstats_${direction}
      echo "  OK $study"
    fi
  done

  # 3) Surface-based Glasser (360 parcels)
  echo "Step 3: Surface projection (Glasser HCP-MMP1)..."
  for study in $studies; do
    if [[ -f "$path/$study/zstats_${direction}.nii.gz" ]]; then
      mri_vol2surf --src "$path/$study/zstats_${direction}.nii.gz" \
                   --srcreg "$SUBJECTS_DIR/fsaverage/mri/transforms/reg.mni152.2mm.dat" \
                   --hemi lh --out "$path/$study/lh.zstats_${direction}.mgh" --cortex --noreshape
      mri_vol2surf --src "$path/$study/zstats_${direction}.nii.gz" \
                   --srcreg "$SUBJECTS_DIR/fsaverage/mri/transforms/reg.mni152.2mm.dat" \
                   --hemi rh --out "$path/$study/rh.zstats_${direction}.mgh" --cortex --noreshape

      mri_segstats --annot fsaverage lh HCP-MMP1 \
                   --i "$path/$study/lh.zstats_${direction}.mgh" \
                   --sum "$path/$study/lh.zstats_${direction}.sum" \
                   --avgwf "$path/$study/lh.zstats_${direction}.txt" --excludeid 0

      mri_segstats --annot fsaverage rh HCP-MMP1 \
                   --i "$path/$study/rh.zstats_${direction}.mgh" \
                   --sum "$path/$study/rh.zstats_${direction}.sum" \
                   --avgwf "$path/$study/rh.zstats_${direction}.txt" --excludeid 0
      echo "  OK $study (Glasser)"
    fi
  done

  # 4) Surface-based Yeo7 networks
  echo "Step 4: Surface projection (Yeo7 networks)..."
  for study in $studies; do
    if [[ -f "$path/$study/lh.zstats_${direction}.mgh" ]]; then
      mri_segstats --annot fsaverage lh Yeo2011_7Networks_N1000 \
                   --i "$path/$study/lh.zstats_${direction}.mgh" \
                   --sum "$path/$study/lh.Yeo7stats_${direction}.sum" \
                   --avgwf "$path/$study/lh.Yeo7stats_${direction}.txt" --excludeid 0
      mri_segstats --annot fsaverage rh Yeo2011_7Networks_N1000 \
                   --i "$path/$study/rh.zstats_${direction}.mgh" \
                   --sum "$path/$study/rh.Yeo7stats_${direction}.sum" \
                   --avgwf "$path/$study/rh.Yeo7stats_${direction}.txt" --excludeid 0
      echo "  OK $study (Yeo7)"
    fi
  done

  # 5) Subcortical volumetric
  echo "Step 5: Subcortical extraction..."
  for study in $studies; do
    if [[ -f "$path/$study/zstats_${direction}.nii.gz" ]]; then
      mri_segstats --i "$path/$study/zstats_${direction}.nii.gz" \
                   --seg "$SUBJECTS_DIR/subcort-atlas.nii.gz" \
                   --sum "$path/$study/sub.cortical_${direction}.sum" \
                   --avgwf "$path/$study/sub.cortical_${direction}.txt" --excludeid 0
      echo "  OK $study (subcortical)"
    fi
  done
done

# 6) Create signed maps (pos - neg)
echo "========================================"
echo "Step 6: Creating signed maps..."
echo "========================================"
for study in $studies; do
  if [[ -f "$path/$study/zstats_pos.nii.gz" && -f "$path/$study/zstats_neg.nii.gz" ]]; then
    cd "$path/$study"
    fslmaths zstats_pos.nii.gz -sub zstats_neg.nii.gz zstats_signed

    mri_vol2surf --src "$path/$study/zstats_signed.nii.gz" \
                 --srcreg "$SUBJECTS_DIR/fsaverage/mri/transforms/reg.mni152.2mm.dat" \
                 --hemi lh --out "$path/$study/lh.zstats_signed.mgh" --cortex --noreshape
    mri_vol2surf --src "$path/$study/zstats_signed.nii.gz" \
                 --srcreg "$SUBJECTS_DIR/fsaverage/mri/transforms/reg.mni152.2mm.dat" \
                 --hemi rh --out "$path/$study/rh.zstats_signed.mgh" --cortex --noreshape

    mri_segstats --annot fsaverage lh HCP-MMP1 \
                 --i "$path/$study/lh.zstats_signed.mgh" \
                 --sum "$path/$study/lh.zstats_signed.sum" \
                 --avgwf "$path/$study/lh.zstats_signed.txt" --excludeid 0
    mri_segstats --annot fsaverage rh HCP-MMP1 \
                 --i "$path/$study/rh.zstats_signed.mgh" \
                 --sum "$path/$study/rh.zstats_signed.sum" \
                 --avgwf "$path/$study/rh.zstats_signed.txt" --excludeid 0

    mri_segstats --annot fsaverage lh Yeo2011_7Networks_N1000 \
                 --i "$path/$study/lh.zstats_signed.mgh" \
                 --sum "$path/$study/lh.Yeo7stats_signed.sum" \
                 --avgwf "$path/$study/lh.Yeo7stats_signed.txt" --excludeid 0
    mri_segstats --annot fsaverage rh Yeo2011_7Networks_N1000 \
                 --i "$path/$study/rh.zstats_signed.mgh" \
                 --sum "$path/$study/rh.Yeo7stats_signed.sum" \
                 --avgwf "$path/$study/rh.Yeo7stats_signed.txt" --excludeid 0

    mri_segstats --i "$path/$study/zstats_signed.nii.gz" \
                 --seg "$SUBJECTS_DIR/subcort-atlas.nii.gz" \
                 --sum "$path/$study/sub.cortical_signed.sum" \
                 --avgwf "$path/$study/sub.cortical_signed.txt" --excludeid 0

    echo "  OK $study (signed)"
  fi
done

echo "Done! Directional extraction complete for _thal studies."
