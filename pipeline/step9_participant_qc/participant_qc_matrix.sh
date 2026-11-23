#!/bin/bash
#SBATCH --account=def-ACCOUNT
#SBATCH --job-name=qc_matrix
#SBATCH --output=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --error=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --chdir=/scratch/USERNAME
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --time=01:00:00
# Participant-level QC matrix: mean |Z| of each participant's connectivity map, for every real study (from the original merged 4D files).
module load StdEnv/2023 python scipy-stack
NC=/scratch/USERNAME/bipolar_network_meta_analysis/null_check; B=/scratch/USERNAME/bipolar_network_meta_analysis/HCP_rsfc
mkdir -p $NC/qc; sort $B/subjects.txt > $NC/qc/ids_sorted.txt
ls -d $B/SCA_ROIS/*/ | xargs -n1 basename | grep -v '^NULL\|^NUMPY_' > $NC/qc/studies.txt
cat > $NC/qc/one.py <<'PY'
import sys, numpy as np; sys.path.insert(0,'/scratch/USERNAME/bipolar_network_meta_analysis/null_check'); import nifti_io
B='/scratch/USERNAME/bipolar_network_meta_analysis/HCP_rsfc'; s=sys.argv[1]; f=f'{B}/SCA_ROIS/{s}/{s}_all_Z.nii.gz'
import os
if not os.path.exists(f): sys.exit()
Z,_=nifti_io.load(f); Z=Z.reshape(-1,Z.shape[3]); m=np.abs(Z).mean(0)   # per volume (sorted-ID order of the original merge)
print(s, Z.shape[1], ' '.join(f'{v:.4f}' for v in m))
PY
cat $NC/qc/studies.txt | parallel --no-notice --jobs 20 "python3 $NC/qc/one.py {}" > $NC/qc/meanabsZ_by_study.txt
echo "studies done: $(wc -l < $NC/qc/meanabsZ_by_study.txt)"; echo DONE
