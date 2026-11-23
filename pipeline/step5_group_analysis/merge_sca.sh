#!/bin/bash
#SBATCH --account=def-ACCOUNT
#SBATCH --job-name=merge_sca
#SBATCH --output=/scratch/USERNAME/logs/merge_sca_%j.out
#SBATCH --error=/scratch/USERNAME/logs/merge_sca_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=02:00:00
#SBATCH --chdir=/scratch/USERNAME

# Load Trillium modules
module load StdEnv/2020
module load fsl/6.0.4
export PATH=$FSLDIR/bin:$PATH

# Base HCP directory and ROI folder
base=/scratch/USERNAME/bipolar_network_meta_analysis/HCP_rsfc
roi_dir=$base/SCA_ROIS

cd "$roi_dir" || { echo "ERROR: cannot cd to $roi_dir"; exit 1; }

# Loop over every study subfolder
for study in */; do
  study=${study%/}  # strip trailing slash
  
  # Skip if it's a symlink (the actual data is elsewhere)
  if [[ -L "$roi_dir/$study" ]]; then
    echo "=== Merging Z-maps for study: $study ==="
    
    # Count available Z-maps
    count=$(ls $base/*/SCA_${study}/dr_stage2_subject00000_Z.nii.gz 2>/dev/null | wc -l)
    echo "  Found $count Z-maps"
    
    if [[ $count -gt 0 ]]; then
      # Perform the merge
      fslmerge -t "$roi_dir/$study/${study}_all_Z.nii.gz" \
        $base/*/SCA_${study}/dr_stage2_subject00000_Z.nii.gz \
        && echo "  ✅ Merged into ${study}_all_Z.nii.gz" \
        || echo "  ⚠️  Merge failed for $study"
    else
      echo "  ⚠️  No Z-maps found for $study"
    fi
  fi
done

echo "✅ Merge complete for all studies"
