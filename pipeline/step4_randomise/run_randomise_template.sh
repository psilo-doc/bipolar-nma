#!/bin/bash
#SBATCH --account=def-ACCOUNT
#SBATCH --job-name=randomise_STUDYNAME
#SBATCH --output=/scratch/USERNAME/logs/randomise_STUDYNAME_%j.out
#SBATCH --error=/scratch/USERNAME/logs/randomise_STUDYNAME_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=04:00:00
#SBATCH --chdir=/scratch/USERNAME

module load StdEnv/2020
module load fsl/6.0.4
export PATH=$FSLDIR/bin:$PATH

study=STUDYNAME
base=/scratch/USERNAME/bipolar_network_meta_analysis/HCP_rsfc
roi_dir=$base/SCA_ROIS
input="$roi_dir/$study/${study}_all_Z.nii.gz"
output_prefix="$roi_dir/$study/${study}_randomise"

echo "=== Running randomise for: $study ==="
echo "Input: $input"

if [[ ! -f "$input" ]]; then
  echo "❌ ERROR: Missing input file: $input"
  exit 1
fi

randomise -i "$input" -o "$output_prefix" -1 -T -n 5000 \
  && echo "✅ randomise complete for $study" \
  || echo "❌ randomise failed for $study"

# Binarized output (Z > 3, pos and neg)
fslmaths "${output_prefix}_tstat1" -thr 3 -bin "${output_prefix}_tstat1_bin_pos_z3"
fslmaths "${output_prefix}_tstat1" -mul -1 -thr 3 -bin "${output_prefix}_tstat1_bin_neg_z3"

echo "✅ Binarization complete for $study"
