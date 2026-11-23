#!/bin/bash
#SBATCH --account=def-ACCOUNT
#SBATCH --job-name=binarize_maps
#SBATCH --output=/scratch/USERNAME/logs/binarize_maps_%j.out
#SBATCH --error=/scratch/USERNAME/logs/binarize_maps_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=01:00:00
#SBATCH --chdir=/scratch/USERNAME

# Load Trillium modules
module load StdEnv/2020
module load fsl/6.0.4
export PATH=$FSLDIR/bin:$PATH

# Arguments
zthr=$1       # e.g., 2 or 3
mode=$2       # combined | separate | both

# Usage instructions
if [[ -z $zthr || -z $mode ]]; then
  echo ""
  echo "❌ ERROR: Missing arguments."
  echo "Usage: sbatch binarize_thresholded_maps.sh <threshold> <mode: combined | separate | both>"
  echo ""
  echo "Examples:"
  echo "  sbatch binarize_thresholded_maps.sh 2 combined     → create abs(Z) > 2 binarized maps"
  echo "  sbatch binarize_thresholded_maps.sh 3 separate     → create Z > 3 and Z < -3 masks"
  echo "  sbatch binarize_thresholded_maps.sh 2.3 both       → create both types at threshold 2.3"
  exit 1
fi

# Validate mode
if [[ "$mode" != "combined" && "$mode" != "separate" && "$mode" != "both" ]]; then
  echo ""
  echo "❌ ERROR: Invalid mode '$mode'"
  echo "Mode must be one of: combined | separate | both"
  exit 1
fi

# Paths
base=/scratch/USERNAME/bipolar_network_meta_analysis/HCP_rsfc
roi_dir=$base/SCA_ROIS

cd "$roi_dir" || { echo "ERROR: cannot cd to $roi_dir"; exit 1; }

# Loop through studies
for study in */; do
  study=${study%/}
  
  # Skip if not a symlink (only process actual study directories)
  [[ ! -L "$roi_dir/$study" ]] && continue
  
  tstat="$roi_dir/$study/${study}_randomise_tstat1.nii.gz"

  if [[ ! -f "$tstat" ]]; then
    echo "⚠️  Skipping $study: tstat file not found"
    continue
  fi

  echo "🔍 Processing $study with Z > $zthr in mode: $mode"

  if [[ $mode == "combined" || $mode == "both" ]]; then
    fslmaths "$tstat" -abs -thr $zthr -bin "$roi_dir/$study/${study}_randomise_tstat1_bin_combined_z${zthr}"
  fi

  if [[ $mode == "separate" || $mode == "both" ]]; then
    fslmaths "$tstat" -thr $zthr -bin "$roi_dir/$study/${study}_randomise_tstat1_bin_pos_z${zthr}"
    fslmaths "$tstat" -mul -1 -thr $zthr -bin "$roi_dir/$study/${study}_randomise_tstat1_bin_neg_z${zthr}"
  fi
done

echo "✅ Binarization complete"
