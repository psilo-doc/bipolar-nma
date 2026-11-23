#!/bin/bash
#SBATCH --account=def-ACCOUNT
#SBATCH --job-name=null_cfg
#SBATCH --output=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --error=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --chdir=/scratch/USERNAME
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --time=08:00:00
# Configuration-preserving random-seed null, end to end: seeds -> per-participant SCA -> group t -> parcellation -> HO subcortex.
set -uo pipefail
mkdir -p /scratch/USERNAME/logs
NC=/scratch/USERNAME/bipolar_network_meta_analysis/null_check
BASE=/scratch/USERNAME/bipolar_network_meta_analysis
ROI=$BASE/HCP_rsfc/SCA_ROIS
REF=$NC/MNI152_T1_2mm_brain_mask.nii.gz
log(){ echo "[$(date '+%H:%M:%S')] $*"; }

module load StdEnv/2023 python scipy-stack
python3 -c "import numpy, scipy; print('python ok', numpy.__version__, scipy.__version__)" || { echo "python module failed"; exit 1; }

# ---- 1. seeds: 20 realisations in parallel (one process each)
log "1/5 generating configuration-preserving seeds"
mkdir -p $NC/seeds_cfg
seq 1 20 | parallel --no-notice --jobs 20 "python3 $NC/make_cfg_null_seeds_trillium.py {} $ROI $NC/studies_125.txt $NC/cfg_masks/cerebral_brain_mask.nii.gz $NC/cfg_masks/gm_ge10pct_mask.nii.gz $NC/seeds_cfg > $NC/seeds_cfg/gen_r{}.log 2>&1"
cat $NC/seeds_cfg/gen_r*.log | grep -c "sets" ; grep -h FAILED $NC/seeds_cfg/gen_r*.log | head
: > $NC/sets_cfg.tsv; for d in $NC/seeds_cfg/NULLC*/; do printf "%s\t%s/all_peaks.nii.gz\n" $(basename $d) ${d%/} >> $NC/sets_cfg.tsv; done
NSETS=$(wc -l < $NC/sets_cfg.tsv); log "seed sets: $NSETS (expect 2500)"
[[ $NSETS -ge 2400 ]] || { echo "too few seed sets"; exit 1; }

# ---- 2. per-participant seed-based connectivity (reproduces dual_regression stage 1+2), 16 workers x 8 threads
log "2/5 participant computation"
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
mkdir -p $NC/partials_cfg $NC/chunks_cfg; rm -f $NC/chunks_cfg/subj_*
split --number=l/16 --numeric-suffixes=1 --suffix-length=2 $BASE/HCP_rsfc/subjects.txt $NC/chunks_cfg/subj_
ls $NC/chunks_cfg/subj_* | parallel --no-notice --jobs 16 "python3 $NC/null_sca_participant.py $NC/sets_cfg.tsv {} $REF '$BASE/input/HCP_fMRI/{ID}/MNINonLinear/Results/rfMRI_REST1_LR/rfMRI_REST1_LR_hp2000_clean.nii.gz' $NC/partials_cfg/{/}.npz > $NC/partials_cfg/{/}.log 2>&1"
log "participants done: $(grep -h 'saved' $NC/partials_cfg/*.log | wc -l) partials"

# ---- 3. group one-sample t (= randomise tstat1) -> SCA_ROIS/<set>/<set>_randomise_tstat1.nii.gz
log "3/5 combine"
python3 $NC/combine_null.py $REF $ROI $NC/null_study_list_cfg.txt $NC/partials_cfg/subj_*.npz || exit 1

# ---- 4. existing step-6 parcellation (surface Yeo7 / HCP-MMP1), run inline in a clean module environment
log "4/5 parcellation ($(wc -l < $NC/null_study_list_cfg.txt) sets)"
( module purge; bash $NC/parcellation_cluster_abs.sh $NC/null_study_list_cfg.txt > /scratch/USERNAME/logs/parcellation_cfg_${SLURM_JOB_ID}.out 2>&1 )
log "parcellation steps completed: $(grep -c '✅' /scratch/USERNAME/logs/parcellation_cfg_${SLURM_JOB_ID}.out)"

# ---- 5. subcortical read-out with the corrected Harvard-Oxford atlas
log "5/5 subcortical (HO)"
module load StdEnv/2023 python scipy-stack
python3 $NC/extract_subcortical_HO.py $NC/HarvardOxford-sub-maxprob-thr25-2mm.nii.gz $ROI $NC/null_study_list_cfg.txt
log "DONE"
