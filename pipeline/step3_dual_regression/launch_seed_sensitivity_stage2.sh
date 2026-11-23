#!/bin/bash
# Trillium, after the SCA_*_<suffix> jobs finish: merge -> randomise (n=500; only tstat1 is used downstream) -> parcellation
# Usage: bash launch_seed_sensitivity_stage2.sh <suffix> merge | randomise | parcellate     (suffix = 4mm or parcel)
base=/scratch/USERNAME/bipolar_network_meta_analysis; roi=$base/HCP_rsfc/SCA_ROIS; suf=${1:?suffix}; list=$base/study_list_$suf.txt
case "$2" in
  merge) module load StdEnv/2020 fsl/6.0.4; export PATH=$FSLDIR/bin:$PATH
    for s in $(cat $list); do n=$(ls $base/HCP_rsfc/*/SCA_${s}/dr_stage2_subject00000_Z.nii.gz 2>/dev/null | wc -l); echo "$s: $n subject Z-maps (expect 428)"
      [ $n -gt 0 ] && fslmerge -t $roi/$s/${s}_all_Z.nii.gz $base/HCP_rsfc/*/SCA_${s}/dr_stage2_subject00000_Z.nii.gz; done ;;
  randomise) for s in $(cat $list); do sed "s/STUDYNAME/$s/g" $base/01_scripts/step4_randomise/run_randomise_template.sh > $roi/$s/run_randomise.sh; sed -i 's/-n 5000/-n 500/' $roi/$s/run_randomise.sh
      [ -f $roi/$s/${s}_all_Z.nii.gz ] && sbatch $roi/$s/run_randomise.sh || echo "skip $s: no merged Z"; done ;;
  parcellate) sbatch $base/01_scripts/step6_parcellation/parcellation_cluster_abs.sh $list ;;
  *) echo "usage: $0 <4mm|parcel> merge|randomise|parcellate" ;;
esac
