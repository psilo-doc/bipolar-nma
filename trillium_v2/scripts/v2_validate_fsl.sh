#!/bin/bash
#SBATCH --account=def-ACCOUNT
#SBATCH --job-name=v2_validate_fsl
#SBATCH --output=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --error=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --chdir=/scratch/USERNAME
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --time=06:00:00
# Dataset v2 validation: the published FSL pipeline (dual_regression stages 1-2 per participant -> fslmerge -> randomise -1 on the 424 participants
# -> step-6 parcellation with ttoz df 423 -> Harvard-Oxford read-out) run on CHANGED v2 seeds, compared voxel-wise and parcel-wise with the numpy
# v2 results (SCA_ROIS_v2). Studies: argument list, default Hatton_2013 Karantonis_2021 (the two most changed seeds). Writes only under v2/validate_fsl/.
set -uo pipefail
BASE=/scratch/USERNAME/bipolar_network_meta_analysis; V2=$BASE/v2; S=$V2/scripts; VAL=$V2/validate_fsl; mkdir -p $VAL /scratch/USERNAME/logs
STUDIES=${@:-Hatton_2013 Karantonis_2021}
log(){ echo "[$(date '+%H:%M:%S')] $*"; }
module load StdEnv/2020; module load fsl/6.0.4; export FSLOUTPUTTYPE=NIFTI_GZ; export PATH=$FSLDIR/bin:$PATH
for st in $STUDIES; do
  SEED=$V2/SCA_ROIS_v2/$st/all_peaks.nii.gz; [[ -f $SEED ]] || { echo "no v2 seed for $st"; exit 1; }
  OUT=$VAL/$st; mkdir -p $OUT/subjects
  log "$st: dual_regression on $(wc -l < $V2/lists/subjects_424.txt) participants"
  run_one(){ ID=$1; O=$OUT/subjects/$ID; [[ -f $O/dr_stage2_subject00000_Z.nii.gz ]] && return 0; rm -rf $O; mkdir -p $O
    dual_regression $SEED 0 -1 0 $O $BASE/input/HCP_fMRI/$ID/MNINonLinear/Results/rfMRI_REST1_LR/rfMRI_REST1_LR_hp2000_clean.nii.gz > $O/dr.log 2>&1; }
  export -f run_one; export SEED OUT BASE
  cat $V2/lists/subjects_424.txt | parallel --no-notice --jobs 40 run_one {}
  NZ=$(ls $OUT/subjects/*/dr_stage2_subject00000_Z.nii.gz | wc -l); log "$st: $NZ Z maps (expect 424)"; [[ $NZ -eq 424 ]] || { echo "missing participant maps"; exit 1; }
  # merge in the order of subjects_424.txt (same order as the numpy partials), then randomise one-sample t (no permutations needed for tstat1)
  fslmerge -t $OUT/${st}_all_Z.nii.gz $(sed "s|^|$OUT/subjects/|; s|$|/dr_stage2_subject00000_Z.nii.gz|" $V2/lists/subjects_424.txt)
  randomise -i $OUT/${st}_all_Z.nii.gz -o $OUT/${st}_randomise -1 -n 1 > $OUT/randomise.log 2>&1
  log "$st: randomise done"
  # parcellation with the step-6 script (df 423) in a private copy of the folder layout the script expects
  mkdir -p $VAL/parc/$st; cp $OUT/${st}_randomise_tstat1.nii.gz $VAL/parc/$st/${st}_randomise_tstat1.nii.gz; echo $st > $VAL/parc/list_$st.txt
done
( module purge; for st in $STUDIES; do bash $S/parcellation_v2_abs.sh $VAL/parc/list_$st.txt $VAL/parc 423 > $VAL/parc/parc_abs_$st.out 2>&1; bash $S/parcellation_v2_signed.sh $VAL/parc/list_$st.txt $VAL/parc 423 > $VAL/parc/parc_signed_$st.out 2>&1; done )
module load StdEnv/2023 python scipy-stack
cat $VAL/parc/list_*.txt > $VAL/parc/list_all.txt
python3 $S/extract_subcortical_HO.py $S/HarvardOxford-sub-maxprob-thr25-2mm.nii.gz $VAL/parc $VAL/parc/list_all.txt
python3 $S/extract_subcortical_HO.py $S/HarvardOxford-sub-maxprob-thr25-2mm.nii.gz $VAL/parc $VAL/parc/list_all.txt --suffix _signed
# ---- comparison with the numpy v2 results
python3 - "$STUDIES" <<'PY'
import sys, os, numpy as np
sys.path.insert(0, '/scratch/USERNAME/bipolar_network_meta_analysis/v2/scripts'); import nifti_io
V2='/scratch/USERNAME/bipolar_network_meta_analysis/v2'; studies=sys.argv[1].split()
ref=nifti_io.load('/scratch/USERNAME/bipolar_network_meta_analysis/null_check/MNI152_T1_2mm_brain_mask.nii.gz')[0]>0
for st in studies:
    f=nifti_io.load(f'{V2}/validate_fsl/parc/{st}/{st}_randomise_tstat1.nii.gz')[0][ref]; n=nifti_io.load(f'{V2}/SCA_ROIS_v2/{st}/{st}_randomise_tstat1.nii.gz')[0][ref]
    ok=np.isfinite(f)&np.isfinite(n)&(f!=0); r=np.corrcoef(f[ok],n[ok])[0,1]; d=np.abs(f[ok]-n[ok])
    print(f'{st}: group t map  r = {r:.6f}  max|FSL-numpy| = {d.max():.4f}  median = {np.median(d):.5f}  (v1 validation: r = 1.00000)')
    for fn in ['lh.Yeo7stats.txt','rh.Yeo7stats.txt','lh.zstats.txt','rh.zstats.txt','sub.cortical_HO.txt','lh.Yeo7stats_signed.txt','rh.Yeo7stats_signed.txt','sub.cortical_HO_signed.txt']:
        a=np.loadtxt(f'{V2}/validate_fsl/parc/{st}/{fn}').ravel(); b=np.loadtxt(f'{V2}/SCA_ROIS_v2/{st}/{fn}').ravel()
        print(f'   {fn:28s} max |FSL - numpy| = {np.abs(a-b).max():.2e}   (network values FSL: {np.round(a[:7],3) if "Yeo" in fn else ""})')
PY
log "DONE validation"
