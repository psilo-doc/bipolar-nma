#!/bin/bash
#SBATCH --account=def-ACCOUNT
#SBATCH --job-name=v2_seeds_sca
#SBATCH --output=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --error=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --chdir=/scratch/USERNAME
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --time=06:00:00
# Dataset v2 (extraction audit, Nov 2026), job 1 of 3: relocated seeds -> per-participant SCA -> group t maps (N = 424 and N = 428),
# for the CHANGED seed sets only (lists/run_real.txt = 28 changed + 3 unchanged controls; lists/run_alt.txt = 20 changed + 1 control) and their relocations.
# Unchanged sets keep their v1 read-outs (copied into this tree by job 3); the relocation RNG is keyed to the index in studies_125.txt, so their v1 relocations are identical.
# Everything is written under $V2; nothing under HCP_rsfc/SCA_ROIS or null_check is touched.
set -uo pipefail
BASE=/scratch/USERNAME/bipolar_network_meta_analysis; V2=$BASE/v2; S=$V2/scripts; LOGS=$V2/logs; mkdir -p $LOGS /scratch/USERNAME/logs
REF=$BASE/null_check/MNI152_T1_2mm_brain_mask.nii.gz
IN="$BASE/input/HCP_fMRI/{ID}/MNINonLinear/Results/rfMRI_REST1_LR/rfMRI_REST1_LR_hp2000_clean.nii.gz"
log(){ echo "[$(date '+%H:%M:%S')] $*"; }
module load StdEnv/2023 python scipy-stack
python3 -c "import numpy, scipy" || { echo "python module failed"; exit 1; }

# ---- 0. participant lists
grep -vxFf $V2/lists/excluded4.txt $BASE/HCP_rsfc/subjects.txt > $V2/lists/subjects_424.txt
[[ $(wc -l < $V2/lists/subjects_424.txt) -eq 424 ]] || { echo "subjects_424.txt has $(wc -l < $V2/lists/subjects_424.txt) lines, expected 424"; exit 1; }
[[ $(ls -d $V2/SCA_ROIS_v2/*/ | wc -l) -eq 119 && $(ls -d $V2/SCA_ROIS_v2_alt/*/ | wc -l) -eq 50 ]] || { echo "seed folders: expected 119 real + 50 alt"; exit 1; }

# ---- 1. configuration-preserving relocated seeds, 20 realisations; list order = studies_125.txt so the RNG seed (300000 + 1000 r + index) of every unchanged study equals v1
log "1/4 relocated seeds"; mkdir -p $V2/seeds_cfg
seq 1 20 | parallel --no-notice --jobs 20 "python3 $S/make_cfg_null_seeds_v2.py {} $V2/SCA_ROIS_v2 $S/studies_125.txt $S/cfg_masks/cerebral_brain_mask.nii.gz $S/cfg_masks/gm_ge10pct_mask.nii.gz $V2/seeds_cfg $V2/lists/run_real.txt > $LOGS/gen_r{}.log 2>&1"
grep -h FAILED $LOGS/gen_r*.log | head; grep -h "skipped" $LOGS/gen_r1.log
: > $V2/lists/sets_nullc.tsv; for d in $V2/seeds_cfg/NULLC*/; do printf "%s\t%s/all_peaks.nii.gz\n" $(basename $d) ${d%/} >> $V2/lists/sets_nullc.tsv; done
NRUN=$(wc -l < $V2/lists/run_real.txt); NSETS=$(wc -l < $V2/lists/sets_nullc.tsv); log "relocated seed sets: $NSETS (expect $((NRUN*20)) = $NRUN x 20)"; [[ $NSETS -eq $((NRUN*20)) ]] || { echo "relocated set count wrong"; exit 1; }
: > $V2/lists/sets_real.tsv; for s in $(cat $V2/lists/run_real.txt); do printf "%s\t%s/all_peaks.nii.gz\n" $s $V2/SCA_ROIS_v2/$s >> $V2/lists/sets_real.tsv; done
: > $V2/lists/sets_alt.tsv;  for s in $(cat $V2/lists/run_alt.txt); do printf "%s\t%s/all_peaks.nii.gz\n" $s $V2/SCA_ROIS_v2_alt/$s >> $V2/lists/sets_alt.tsv; done
cat $V2/lists/sets_real.tsv $V2/lists/sets_alt.tsv $V2/lists/sets_nullc.tsv > $V2/lists/sets_all.tsv; log "all sets: $(wc -l < $V2/lists/sets_all.tsv) (expect 31 + 21 + 620 = 672)"
cut -f1 $V2/lists/sets_real.tsv > $V2/lists/list_real.txt; cut -f1 $V2/lists/sets_alt.tsv > $V2/lists/list_alt.txt; cut -f1 $V2/lists/sets_nullc.tsv > $V2/lists/list_nullc.txt

# ---- 2. per-participant seed-based connectivity, every set at once; 16 chunks of the 424 + the 4 excluded as a 17th chunk
log "2/4 participant computation"; export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
mkdir -p $V2/partials $V2/chunks; rm -f $V2/chunks/subj_*
split --number=l/16 --numeric-suffixes=1 --suffix-length=2 $V2/lists/subjects_424.txt $V2/chunks/subj_
cp $V2/lists/excluded4.txt $V2/chunks/subj_excl4
ls $V2/chunks/subj_* | parallel --no-notice --jobs 16 "python3 $S/null_sca_participant.py $V2/lists/sets_all.tsv {} $REF '$IN' $V2/partials/{/}.npz > $V2/partials/{/}.log 2>&1"
log "partials saved: $(grep -l 'saved' $V2/partials/*.log | wc -l) of 17"
[[ $(grep -l 'saved' $V2/partials/*.log | wc -l) -eq 17 ]] || { echo "a participant chunk failed"; grep -L saved $V2/partials/*.log; exit 1; }

# ---- 3. group t (= randomise -1 tstat1), N = 424 for every set; N = 428 for the real sets (with/without comparison for the participant QC)
log "3/4 combine"
python3 $S/combine_null.py $REF $V2/SCA_ROIS_v2     $V2/lists/out_real.txt  $V2/partials/subj_[0-9]*.npz --only $V2/lists/list_real.txt  2>&1 | tee $LOGS/combine_real.log  || exit 1
python3 $S/combine_null.py $REF $V2/SCA_ROIS_v2_alt $V2/lists/out_alt.txt   $V2/partials/subj_[0-9]*.npz --only $V2/lists/list_alt.txt   2>&1 | tee $LOGS/combine_alt.log   || exit 1
python3 $S/combine_null.py $REF $V2/seeds_cfg       $V2/lists/out_nullc.txt $V2/partials/subj_[0-9]*.npz --only $V2/lists/list_nullc.txt 2>&1 | tee $LOGS/combine_nullc.log || exit 1
mkdir -p $V2/SCA_ROIS_v2_N428
python3 $S/combine_null.py $REF $V2/SCA_ROIS_v2_N428 $V2/lists/out_real_N428.txt $V2/partials/subj_*.npz --only $V2/lists/list_real.txt 2>&1 | tee $LOGS/combine_real_N428.log || exit 1
grep -h "N=" $LOGS/combine_*.log
log "4/4 DONE job 1"
