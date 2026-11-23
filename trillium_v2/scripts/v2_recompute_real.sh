#!/bin/bash
#SBATCH --account=def-ACCOUNT
#SBATCH --job-name=v2_recompute_real
#SBATCH --output=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --error=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --chdir=/scratch/USERNAME
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --time=05:00:00
# Dataset v2, job 4: recompute ALL 119 real seed sets and all 50 seed-extent sets directly on the 424 participants (and the 428 for Table S15),
# replacing the rev-1 N = 424 read-outs that job 3 copied for the unchanged studies (those were built by subtracting the four excluded participants
# from 428-participant sums made with an earlier script generation and differ from a direct computation by ~0.5 %). Relocated seeds are not touched
# (their v1 values matched the direct computation to 1e-5). Then: every N = 428 map is compared with the original FSL read-outs (expect <= 2e-5).
set -uo pipefail
BASE=/scratch/USERNAME/bipolar_network_meta_analysis; V2=$BASE/v2; S=$V2/scripts; LOGS=$V2/logs; HO=$S/HarvardOxford-sub-maxprob-thr25-2mm.nii.gz
REF=$BASE/null_check/MNI152_T1_2mm_brain_mask.nii.gz; IN="$BASE/input/HCP_fMRI/{ID}/MNINonLinear/Results/rfMRI_REST1_LR/rfMRI_REST1_LR_hp2000_clean.nii.gz"
log(){ echo "[$(date '+%H:%M:%S')] $*"; }
module load StdEnv/2023 python scipy-stack
# keep the job-1 read-outs of the 31 run sets for a consistency check afterwards
mkdir -p $V2/_job1_readouts; for s in $(cat $V2/lists/run_real.txt); do mkdir -p $V2/_job1_readouts/$s; cp $V2/SCA_ROIS_v2/$s/*.txt $V2/_job1_readouts/$s/ 2>/dev/null; done
# ---- 1. all real + all alt sets
: > $V2/lists/sets_real_all.tsv; for d in $V2/SCA_ROIS_v2/*/; do printf "%s\t%s/all_peaks.nii.gz\n" $(basename $d) ${d%/} >> $V2/lists/sets_real_all.tsv; done
: > $V2/lists/sets_alt_all.tsv;  for d in $V2/SCA_ROIS_v2_alt/*/; do printf "%s\t%s/all_peaks.nii.gz\n" $(basename $d) ${d%/} >> $V2/lists/sets_alt_all.tsv; done
cat $V2/lists/sets_real_all.tsv $V2/lists/sets_alt_all.tsv > $V2/lists/sets_realalt.tsv
cut -f1 $V2/lists/sets_real_all.tsv > $V2/lists/list_real_all.txt; cut -f1 $V2/lists/sets_alt_all.tsv > $V2/lists/list_alt_all.txt
log "sets: $(wc -l < $V2/lists/sets_real_all.tsv) real + $(wc -l < $V2/lists/sets_alt_all.tsv) alt (expect 119 + 50)"
[[ $(wc -l < $V2/lists/sets_real_all.tsv) -eq 119 && $(wc -l < $V2/lists/sets_alt_all.tsv) -eq 50 ]] || { echo "set counts wrong"; exit 1; }
# ---- 2. participant pass (16 chunks of the 424 + the 4 excluded), 169 sets
export OMP_NUM_THREADS=8 OPENBLAS_NUM_THREADS=8 MKL_NUM_THREADS=8
mkdir -p $V2/partials_all; ls $V2/chunks/subj_* | parallel --no-notice --jobs 17 "python3 $S/null_sca_participant.py $V2/lists/sets_realalt.tsv {} $REF '$IN' $V2/partials_all/{/}.npz > $V2/partials_all/{/}.log 2>&1"
log "partials saved: $(grep -l 'saved' $V2/partials_all/*.log | wc -l) of 17"; [[ $(grep -l 'saved' $V2/partials_all/*.log | wc -l) -eq 17 ]] || { echo "a participant chunk failed"; exit 1; }
# ---- 3. combine
python3 $S/combine_null.py $REF $V2/SCA_ROIS_v2      $V2/lists/out_real_all.txt      $V2/partials_all/subj_[0-9]*.npz --only $V2/lists/list_real_all.txt 2>&1 | tee $LOGS/combine_real_all.log || exit 1
python3 $S/combine_null.py $REF $V2/SCA_ROIS_v2_alt  $V2/lists/out_alt_all.txt       $V2/partials_all/subj_[0-9]*.npz --only $V2/lists/list_alt_all.txt  2>&1 | tee $LOGS/combine_alt_all.log  || exit 1
python3 $S/combine_null.py $REF $V2/SCA_ROIS_v2_N428 $V2/lists/out_real_all_N428.txt $V2/partials_all/subj_*.npz      --only $V2/lists/list_real_all.txt 2>&1 | tee $LOGS/combine_real_all_N428.log || exit 1
grep -h "N=" $LOGS/combine_*_all*.log
# ---- 4. parcellation + HO
run(){ log "parcellation $1 on $(wc -l < $3) sets in $2 (df $4)"; ( module purge; bash $S/parcellation_v2_$1.sh $3 $2 $4 > $LOGS/parc_$1_$(basename $2)_$4_all.out 2>&1 ); log "  steps ok: $(grep -c '✅' $LOGS/parc_$1_$(basename $2)_$4_all.out)"; }
for v in abs signed pos neg; do run $v $V2/SCA_ROIS_v2 $V2/lists/out_real_all.txt 423; done
run abs $V2/SCA_ROIS_v2_alt $V2/lists/out_alt_all.txt 423
run abs $V2/SCA_ROIS_v2_N428 $V2/lists/out_real_all_N428.txt 427; run signed $V2/SCA_ROIS_v2_N428 $V2/lists/out_real_all_N428.txt 427
module load StdEnv/2023 python scipy-stack
python3 $S/extract_subcortical_HO.py $HO $V2/SCA_ROIS_v2 $V2/lists/out_real_all.txt; for v in signed pos neg; do python3 $S/extract_subcortical_HO.py $HO $V2/SCA_ROIS_v2 $V2/lists/out_real_all.txt --suffix _$v; done
python3 $S/extract_subcortical_HO.py $HO $V2/SCA_ROIS_v2_alt $V2/lists/out_alt_all.txt
python3 $S/extract_subcortical_HO.py $HO $V2/SCA_ROIS_v2_N428 $V2/lists/out_real_all_N428.txt; python3 $S/extract_subcortical_HO.py $HO $V2/SCA_ROIS_v2_N428 $V2/lists/out_real_all_N428.txt --suffix _signed
# ---- 5. checks: (a) the 31 job-1 sets reproduce themselves; (b) every N = 428 map equals the original FSL read-out
python3 - <<'PY'
import numpy as np, os
V2='/scratch/USERNAME/bipolar_network_meta_analysis/v2'; ROI1='/scratch/USERNAME/bipolar_network_meta_analysis/HCP_rsfc/SCA_ROIS'
F=['lh.Yeo7stats.txt','rh.Yeo7stats.txt','lh.zstats.txt','rh.zstats.txt','sub.cortical_HO.txt']
bad=[]; 
for s in open(f'{V2}/lists/run_real.txt').read().split():
    for f in F:
        d=np.abs(np.loadtxt(f'{V2}/SCA_ROIS_v2/{s}/{f}')-np.loadtxt(f'{V2}/_job1_readouts/{s}/{f}')).max()
        if d>2e-5: bad.append((s,f,float(d)))
print('(a) job-4 vs job-1 for the 31 run sets, differences > 2e-5:', bad)
F2=['lh.Yeo7stats.txt','rh.Yeo7stats.txt','lh.zstats.txt','rh.zstats.txt','sub.cortical.txt']; res=[]; miss=[]
for s in open(f'{V2}/lists/list_real_all.txt').read().split():
    mx=0.0
    for f in F2:
        p1=f'{ROI1}/{s}/{f}'; p2=f'{V2}/SCA_ROIS_v2_N428/{s}/{f}'
        if not os.path.exists(p1): miss.append((s,f)); continue
        mx=max(mx, float(np.abs(np.loadtxt(p2)-np.loadtxt(p1)).max()))
    res.append((s,mx))
res.sort(key=lambda x:-x[1]); print('(b) v2 N428 vs original FSL N428, worst 10:', res[:10]); print('    sets with max diff > 1e-4:', [r for r in res if r[1]>1e-4]); print('    FSL read-outs missing:', miss[:10])
open(f'{V2}/lists/fsl_identity_N428.txt','w').write('\n'.join(f'{s}\t{d:.6f}' for s,d in res)+'\n')
PY
# ---- 6. re-pack
cd $BASE && find v2/SCA_ROIS_v2 v2/SCA_ROIS_v2_alt v2/SCA_ROIS_v2_N428 v2/seeds_cfg \( -name '*.txt' -o -name 'manifest_*.csv' \) > $V2/lists/readout_files.txt
tar czf $V2/v2_readouts_$(date +%Y%m%d)_recomputed.tgz v2/lists v2/logs -T $V2/lists/readout_files.txt && ls -la $V2/v2_readouts_*recomputed.tgz
log "DONE job 4"
