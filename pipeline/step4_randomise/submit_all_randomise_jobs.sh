#!/bin/bash

# Submit all randomise jobs on Trillium
# Run this after merge_sca.sh completes

roi_dir=/scratch/USERNAME/bipolar_network_meta_analysis/HCP_rsfc/SCA_ROIS
peak_dir=/scratch/USERNAME/bipolar_network_meta_analysis/02_peak_outputs

echo "Submitting randomise jobs..."

# CT Studies
cd ${peak_dir}/ct_studies/centroid_8mm_spheres
for dir in */; do
  dir=${dir%/}
  [[ "$dir" == "documentation" ]] && continue
  
  merged="$roi_dir/$dir/${dir}_all_Z.nii.gz"
  if [[ -f "$merged" ]]; then
    echo "Submitting randomise for $dir"
    sbatch "${dir}/run_randomise.sh"
  else
    echo "⚠️ Skipping $dir: merged file not found"
  fi
done

# Coordinate Studies
cd ${peak_dir}/coordinate_studies
for dir in */; do
  dir=${dir%/}
  merged="$roi_dir/$dir/${dir}_all_Z.nii.gz"
  if [[ -f "$merged" ]]; then
    echo "Submitting randomise for $dir"
    sbatch "${dir}/run_randomise.sh"
  else
    echo "⚠️ Skipping $dir: merged file not found"
  fi
done

# Non-coordinate Studies
cd ${peak_dir}/non_coordinate
for dir in */; do
  dir=${dir%/}
  merged="$roi_dir/$dir/${dir}_all_Z.nii.gz"
  if [[ -f "$merged" ]]; then
    echo "Submitting randomise for $dir"
    sbatch "${dir}/run_randomise.sh"
  else
    echo "⚠️ Skipping $dir: merged file not found"
  fi
done

echo "✅ All randomise jobs submitted"
