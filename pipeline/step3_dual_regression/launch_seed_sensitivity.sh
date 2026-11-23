#!/bin/bash
# Trillium: link one sensitivity seed set into SCA_ROIS and submit dual regression per study.
# Usage: bash launch_seed_sensitivity.sh <subfolder under sensitivity_analysis> <suffix> [--dry-run]
#   e.g. bash launch_seed_sensitivity.sh centroid_4mm_spheres 4mm
#        bash launch_seed_sensitivity.sh full_parcels parcel
base=/scratch/USERNAME/bipolar_network_meta_analysis
src=$base/02_peak_outputs/ct_studies/sensitivity_analysis/${1:?subfolder}; suf=${2:?suffix}
[ -d "$src" ] || { echo "no such folder: $src"; exit 1; }
cd $base/HCP_rsfc/SCA_ROIS || exit 1
n=0; : > $base/study_list_$suf.txt
for d in $src/*_$suf/; do s=$(basename "$d"); ln -sfn "$src/$s" "$s"; echo "$s" >> $base/study_list_$suf.txt
  if [ "$3" = "--dry-run" ]; then echo "would submit $s/scinet_SCAsubmit.sh"; else sbatch "$s/scinet_SCAsubmit.sh"; fi; n=$((n+1)); done
echo "$n studies linked; list: $base/study_list_$suf.txt"
echo "monitor:  squeue -u USERNAME | grep -c SCA_      then:  bash launch_seed_sensitivity_stage2.sh $suf merge | randomise | parcellate"
