#!/bin/bash
#SBATCH --account=def-ACCOUNT
#SBATCH --job-name=v2_fix_sets
#SBATCH --output=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --error=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --chdir=/scratch/USERNAME
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --time=03:00:00
# Dataset v2 patch (18 Nov 2026). Two seeds were corrected after job 1: Adler_2007_thal (the posterior-cingulate mirror edit had not reached
# thalamus_coordinates.xlsx) and Woo_2021_all (L_transverse_temporal -> L_superior_temporal; also its 4-mm and full-parcel variants).
# lists/fix_real.txt (real sets: new seed + 20 relocations each, N = 424 and 428) and lists/fix_alt.txt (seed-extent sets, N = 424).
# Only those folders are rewritten; everything else under v2/ is untouched. Old read-outs are kept in v2/_pre_fix_<date>/.
set -uo pipefail
BASE=/scratch/USERNAME/bipolar_network_meta_analysis; V2=$BASE/v2; S=$V2/scripts; LOGS=$V2/logs; HO=$S/HarvardOxford-sub-maxprob-thr25-2mm.nii.gz
REF=$BASE/null_check/MNI152_T1_2mm_brain_mask.nii.gz; IN="$BASE/input/HCP_fMRI/{ID}/MNINonLinear/Results/rfMRI_REST1_LR/rfMRI_REST1_LR_hp2000_clean.nii.gz"
log(){ echo "[$(date '+%H:%M:%S')] $*"; }
module load StdEnv/2023 python scipy-stack
FR=$V2/lists/fix_real.txt; FA=$V2/lists/fix_alt.txt; PRE=$V2/_pre_fix_$(date +%Y%m%d); mkdir -p $PRE
# ---- 0. guard: the seeds on disk are the rebuilt ones
(cd $V2 && md5sum -c lists/fix_md5.txt) || { echo "ABORT: a seed in SCA_ROIS_v2(_alt) is not the rebuilt one; rsync the tree first"; exit 1; }
# ---- 1. clear stale read-outs (copies kept)
for s in $(cat $FR); do cp -r $V2/SCA_ROIS_v2/$s $PRE/ 2>/dev/null; mkdir -p $PRE/N428; cp -r $V2/SCA_ROIS_v2_N428/$s $PRE/N428/ 2>/dev/null; rm -f $V2/SCA_ROIS_v2/$s/*.txt $V2/SCA_ROIS_v2_N428/$s/*.txt; for r in $(seq 1 20); do cp -r $V2/seeds_cfg/NULLC${r}_$s $PRE/ 2>/dev/null; rm -rf $V2/seeds_cfg/NULLC${r}_$s; done; done
for s in $(cat $FA); do mkdir -p $PRE/alt; cp -r $V2/SCA_ROIS_v2_alt/$s $PRE/alt/ 2>/dev/null; rm -f $V2/SCA_ROIS_v2_alt/$s/*.txt; done
# ---- 2. relocations for the real sets (RNG = 300000 + 1000 r + index in studies_125.txt, as in job 1)
log "1/5 relocated seeds"; seq 1 20 | parallel --no-notice --jobs 20 "python3 $S/make_cfg_null_seeds_v2.py {} $V2/SCA_ROIS_v2 $S/studies_125.txt $S/cfg_masks/cerebral_brain_mask.nii.gz $S/cfg_masks/gm_ge10pct_mask.nii.gz $V2/seeds_cfg $FR > $LOGS/genfix_r{}.log 2>&1"
grep -h FAILED $LOGS/genfix_r*.log | head
NR=$(wc -l < $FR); NN=0; for s in $(cat $FR); do NN=$((NN+$(ls -d $V2/seeds_cfg/NULLC*_$s/ | wc -l))); done; [[ $NN -eq $((NR*20)) ]] || { echo "expected $((NR*20)) relocations, found $NN"; exit 1; }
: > $V2/lists/sets_fix.tsv; : > $V2/lists/list_fix_real.txt; : > $V2/lists/list_fix_nullc.txt; : > $V2/lists/list_fix_alt.txt
for s in $(cat $FR); do printf "%s\t%s/all_peaks.nii.gz\n" $s $V2/SCA_ROIS_v2/$s >> $V2/lists/sets_fix.tsv; echo $s >> $V2/lists/list_fix_real.txt; for r in $(seq 1 20); do printf "%s\t%s/all_peaks.nii.gz\n" NULLC${r}_$s $V2/seeds_cfg/NULLC${r}_$s >> $V2/lists/sets_fix.tsv; echo NULLC${r}_$s >> $V2/lists/list_fix_nullc.txt; done; done
for s in $(cat $FA); do printf "%s\t%s/all_peaks.nii.gz\n" $s $V2/SCA_ROIS_v2_alt/$s >> $V2/lists/sets_fix.tsv; echo $s >> $V2/lists/list_fix_alt.txt; done
log "sets to compute: $(wc -l < $V2/lists/sets_fix.tsv)"
# ---- 3. participants (same 17 chunks as job 1)
log "2/5 participant computation"; export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8; mkdir -p $V2/partials_fix; rm -f $V2/partials_fix/*
ls $V2/chunks/subj_* | parallel --no-notice --jobs 17 "python3 $S/null_sca_participant.py $V2/lists/sets_fix.tsv {} $REF '$IN' $V2/partials_fix/{/}.npz > $V2/partials_fix/{/}.log 2>&1"
[[ $(grep -l 'saved' $V2/partials_fix/*.log | wc -l) -eq 17 ]] || { echo "a participant chunk failed"; grep -L saved $V2/partials_fix/*.log; exit 1; }
# ---- 4. combine
log "3/5 combine"
python3 $S/combine_null.py $REF $V2/SCA_ROIS_v2      $V2/lists/out_fix_real.txt      $V2/partials_fix/subj_[0-9]*.npz --only $V2/lists/list_fix_real.txt  2>&1 | tee $LOGS/combine_fix_real.log  || exit 1
python3 $S/combine_null.py $REF $V2/SCA_ROIS_v2_alt  $V2/lists/out_fix_alt.txt       $V2/partials_fix/subj_[0-9]*.npz --only $V2/lists/list_fix_alt.txt   2>&1 | tee $LOGS/combine_fix_alt.log   || exit 1
python3 $S/combine_null.py $REF $V2/seeds_cfg        $V2/lists/out_fix_nullc.txt     $V2/partials_fix/subj_[0-9]*.npz --only $V2/lists/list_fix_nullc.txt 2>&1 | tee $LOGS/combine_fix_nullc.log || exit 1
python3 $S/combine_null.py $REF $V2/SCA_ROIS_v2_N428 $V2/lists/out_fix_real_N428.txt $V2/partials_fix/subj_*.npz      --only $V2/lists/list_fix_real.txt  2>&1 | tee $LOGS/combine_fix_real_N428.log || exit 1
grep -h "N=" $LOGS/combine_fix_*.log
# ---- 5. parcellation + HO
log "4/5 parcellation"
run(){ log "parcellation $1 on $(wc -l < $3) sets in $2 (df $4)"; ( module purge; bash $S/parcellation_v2_$1.sh $3 $2 $4 > $LOGS/parc_fix_$1_$(basename $2)_$4.out 2>&1 ); log "  steps ok: $(grep -c '✅' $LOGS/parc_fix_$1_$(basename $2)_$4.out)"; }
for v in abs signed pos neg; do run $v $V2/SCA_ROIS_v2 $V2/lists/out_fix_real.txt 423; done
run abs $V2/SCA_ROIS_v2_alt $V2/lists/out_fix_alt.txt 423
run abs $V2/seeds_cfg $V2/lists/out_fix_nullc.txt 423; run signed $V2/seeds_cfg $V2/lists/out_fix_nullc.txt 423
run abs $V2/SCA_ROIS_v2_N428 $V2/lists/out_fix_real_N428.txt 427; run signed $V2/SCA_ROIS_v2_N428 $V2/lists/out_fix_real_N428.txt 427
module load StdEnv/2023 python scipy-stack
python3 $S/extract_subcortical_HO.py $HO $V2/SCA_ROIS_v2 $V2/lists/out_fix_real.txt; for v in signed pos neg; do python3 $S/extract_subcortical_HO.py $HO $V2/SCA_ROIS_v2 $V2/lists/out_fix_real.txt --suffix _$v; done
python3 $S/extract_subcortical_HO.py $HO $V2/SCA_ROIS_v2_alt $V2/lists/out_fix_alt.txt
python3 $S/extract_subcortical_HO.py $HO $V2/seeds_cfg $V2/lists/out_fix_nullc.txt; python3 $S/extract_subcortical_HO.py $HO $V2/seeds_cfg $V2/lists/out_fix_nullc.txt --suffix _signed
python3 $S/extract_subcortical_HO.py $HO $V2/SCA_ROIS_v2_N428 $V2/lists/out_fix_real_N428.txt; python3 $S/extract_subcortical_HO.py $HO $V2/SCA_ROIS_v2_N428 $V2/lists/out_fix_real_N428.txt --suffix _signed
# ---- 6. pack
log "5/5 pack"; cd $BASE; : > $V2/lists/readout_files_fix.txt
for s in $(cat $FR); do find v2/SCA_ROIS_v2/$s v2/SCA_ROIS_v2_N428/$s v2/seeds_cfg/NULLC*_$s \( -name '*.txt' -o -name 'manifest_*.csv' \) >> $V2/lists/readout_files_fix.txt; done
for s in $(cat $FA); do find v2/SCA_ROIS_v2_alt/$s \( -name '*.txt' -o -name 'manifest_*.csv' \) >> $V2/lists/readout_files_fix.txt; done
tar czf $V2/v2_readouts_fix_$(date +%Y%m%d).tgz v2/lists/out_fix_*.txt v2/lists/list_fix_*.txt v2/lists/sets_fix.tsv v2/logs/combine_fix_*.log -T $V2/lists/readout_files_fix.txt && ls -la $V2/v2_readouts_fix_*.tgz
log "DONE fix job"
