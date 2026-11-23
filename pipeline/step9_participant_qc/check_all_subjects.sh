#!/bin/bash
#SBATCH --account=def-ACCOUNT
#SBATCH --job-name=chk_subj
#SBATCH --output=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --error=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --chdir=/scratch/USERNAME
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --time=01:30:00
# Compare, for every participant, the numpy Z map (from the current input data) with the stored FSL dr_stage2 Z map (Adler_2005).
module load StdEnv/2023 python scipy-stack
NC=/scratch/USERNAME/bipolar_network_meta_analysis/null_check; B=/scratch/USERNAME/bipolar_network_meta_analysis
mkdir -p $NC/chk; rm -f $NC/chk/subj_*
split --number=l/16 --numeric-suffixes=1 --suffix-length=2 $B/HCP_rsfc/subjects.txt $NC/chk/subj_
export OMP_NUM_THREADS=8
ls $NC/chk/subj_* | parallel --no-notice --jobs 16 "python3 $NC/per_subject_check.py Adler_2005 {} > {}.out 2>&1"
cat $NC/chk/subj_*.out > $NC/chk/all_subjects_Adler_2005.txt
echo "participants checked: $(grep -c 'r=' $NC/chk/all_subjects_Adler_2005.txt)"
echo "participants NOT matching (r<0.9999 or slope off):"; awk '/r=/{split($3,a,"=");split($4,b,"="); if (a[2]<0.9999 || b[2]<0.999 || b[2]>1.001) print}' $NC/chk/all_subjects_Adler_2005.txt
grep -v 'r=' $NC/chk/all_subjects_Adler_2005.txt | head
echo DONE
