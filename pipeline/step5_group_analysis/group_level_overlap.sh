#!/bin/bash
#SBATCH --account=def-ACCOUNT
#SBATCH --job-name=group_overlap
#SBATCH --output=/scratch/USERNAME/logs/group_overlap_%j.out
#SBATCH --error=/scratch/USERNAME/logs/group_overlap_%j.err
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --time=01:00:00
#SBATCH --chdir=/scratch/USERNAME

# Load Trillium modules
module load StdEnv/2020
module load fsl/6.0.4
export PATH=$FSLDIR/bin:$PATH

# --- Define directories ---
group=main_analysis
roi_dir=/scratch/USERNAME/bipolar_network_meta_analysis/HCP_rsfc/SCA_ROIS
out_dir=/scratch/USERNAME/bipolar_network_meta_analysis/group_results

# --- Study list file passed as first argument ---
study_file=$1

# --- Validate argument ---
if [[ ! -f "$study_file" ]]; then
  echo ""
  echo "❌ ERROR: Please provide a text file containing study names (one per line)."
  echo "Usage: sbatch group_level_overlap.sh study_list.txt"
  exit 1
fi

mkdir -p "$out_dir"
cd "$roi_dir" || exit 1

echo "🧠 Creating group overlap maps for: $group"
echo "Included studies:"
cat "$study_file"

# --- Clean old results ---
rm -f "$out_dir/${group}_studies_"*.nii.gz "$out_dir/${group}_cluster_"* \
      "$out_dir/${group}_lmax.txt" "$out_dir/${group}_cluster_table.txt"

# --- Initialize empty images using MNI template ---
fslmaths $FSLDIR/data/standard/MNI152_T1_2mm.nii.gz -mul 0 "$out_dir/${group}_studies_pos" -odt float
fslmaths $FSLDIR/data/standard/MNI152_T1_2mm.nii.gz -mul 0 "$out_dir/${group}_studies_neg" -odt float

# --- Loop through each study ---
while IFS= read -r study; do
  [[ -z "$study" ]] && continue
  
  pos_map="$roi_dir/$study/mean_${study}_tstat1_bin_pos_z3.nii.gz"
  neg_map="$roi_dir/$study/mean_${study}_tstat1_bin_neg_z3.nii.gz"
  
  if [[ -f "$pos_map" && -f "$neg_map" ]]; then
    echo "➕ Adding $study"
    fslmaths "$out_dir/${group}_studies_pos" -add "$pos_map" "$out_dir/${group}_studies_pos"
    fslmaths "$out_dir/${group}_studies_neg" -add "$neg_map" "$out_dir/${group}_studies_neg"
  else
    echo "⚠️  Skipping $study: binarized maps not found"
  fi
done < "$study_file"

# --- Combine positive + negative maps ---
fslmaths "$out_dir/${group}_studies_pos" -add "$out_dir/${group}_studies_neg" "$out_dir/${group}_studies_combined"

# --- Cluster analysis ---
cluster -i "$out_dir/${group}_studies_combined.nii.gz" -t 74 \
  --oindex="$out_dir/${group}_cluster_index.nii.gz" \
  --olmax="$out_dir/${group}_lmax.txt" \
  --osize="$out_dir/${group}_cluster_size.nii.gz" \
  > "$out_dir/${group}_cluster_table.txt"

echo "✅ Group overlap and clustering complete — results saved in: $out_dir"
