#!/bin/bash
# Interactive validation (~3 min on a login/dev node): numpy pipeline vs existing FSL per-subject Z maps, 3 real studies, 2 participants.
module load StdEnv/2023 python scipy-stack 2>/dev/null || module load StdEnv/2020 python scipy-stack
module load fsl/6.0.7.7 2>/dev/null || module load fsl/6.0.4
NC=/scratch/USERNAME/bipolar_network_meta_analysis/null_check; B=/scratch/USERNAME/bipolar_network_meta_analysis
cp -n $FSLDIR/data/standard/MNI152_T1_2mm_brain_mask.nii.gz $NC/
head -2 $B/HCP_rsfc/subjects.txt > $NC/test2.txt
grep -m3 '^NUMPY_' $NC/sets.tsv > $NC/sets_test.tsv
OMP_NUM_THREADS=8 python3 $NC/null_sca_participant.py $NC/sets_test.tsv $NC/test2.txt $NC/MNI152_T1_2mm_brain_mask.nii.gz "$B/input/HCP_fMRI/{ID}/MNINonLinear/Results/rfMRI_REST1_LR/rfMRI_REST1_LR_hp2000_clean.nii.gz" $NC/test2.npz || exit 1
python3 - <<'PY'
import sys, numpy as np
NC='/scratch/USERNAME/bipolar_network_meta_analysis/null_check'; B='/scratch/USERNAME/bipolar_network_meta_analysis/HCP_rsfc'
sys.path.insert(0, NC); import nifti_io
d=np.load(f'{NC}/test2.npz'); ref=nifti_io.load(f'{NC}/MNI152_T1_2mm_brain_mask.nii.gz')[0]>0
subs=list(d['subjects']); names=list(d['names'])
for k,nm in enumerate(names):
    st=nm.replace('NUMPY_','')
    try: fs=[nifti_io.load(f'{B}/{s}/SCA_{st}/dr_stage2_subject00000_Z.nii.gz')[0][ref] for s in subs]
    except Exception as e: print(st, 'no FSL map:', e); continue
    fsl=np.sum(fs,0); ok=np.isfinite(fsl)&(d['n']==len(subs))&(fsl!=0)
    r=np.corrcoef(d['ssum'][k][ok], fsl[ok])[0,1]; slope=np.polyfit(fsl[ok], d['ssum'][k][ok],1)[0]
    print(f'{st}: r(numpy vs FSL summed Z) = {r:.5f}  slope = {slope:.4f}  (want r>0.99, slope~1)')
PY
