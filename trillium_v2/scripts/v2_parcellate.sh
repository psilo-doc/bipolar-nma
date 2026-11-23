#!/bin/bash
#SBATCH --account=def-ACCOUNT
#SBATCH --job-name=v2_parcellate
#SBATCH --output=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --error=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --chdir=/scratch/USERNAME
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=08:00:00
# Dataset v2, job 2 of 3: step-6 parcellation of every v2 group map (df 423 for N = 424; df 427 for the N = 428 real sets) + Harvard-Oxford subcortical read-out.
set -uo pipefail
BASE=/scratch/USERNAME/bipolar_network_meta_analysis; V2=$BASE/v2; S=$V2/scripts; LOGS=$V2/logs; HO=$S/HarvardOxford-sub-maxprob-thr25-2mm.nii.gz
log(){ echo "[$(date '+%H:%M:%S')] $*"; }
run(){ # variant roi list df
  log "parcellation $1 on $(wc -l < $3) sets in $2 (df $4)"; ( module purge; bash $S/parcellation_v2_$1.sh $3 $2 $4 > $LOGS/parc_$1_$(basename $2)_$4.out 2>&1 ); log "  steps ok: $(grep -c '✅' $LOGS/parc_$1_$(basename $2)_$4.out)"; }
# N = 424
run abs    $V2/SCA_ROIS_v2      $V2/lists/out_real.txt  423
run signed $V2/SCA_ROIS_v2      $V2/lists/out_real.txt  423
run pos    $V2/SCA_ROIS_v2      $V2/lists/out_real.txt  423
run neg    $V2/SCA_ROIS_v2      $V2/lists/out_real.txt  423
run abs    $V2/SCA_ROIS_v2_alt  $V2/lists/out_alt.txt   423
run abs    $V2/seeds_cfg        $V2/lists/out_nullc.txt 423
run signed $V2/seeds_cfg        $V2/lists/out_nullc.txt 423
# N = 428 (real sets only; with/without comparison for the participant QC)
run abs    $V2/SCA_ROIS_v2_N428 $V2/lists/out_real_N428.txt 427
run signed $V2/SCA_ROIS_v2_N428 $V2/lists/out_real_N428.txt 427
# Harvard-Oxford subcortical means of the group Z maps
module load StdEnv/2023 python scipy-stack
python3 $S/extract_subcortical_HO.py $HO $V2/SCA_ROIS_v2 $V2/lists/out_real.txt
for v in signed pos neg; do python3 $S/extract_subcortical_HO.py $HO $V2/SCA_ROIS_v2 $V2/lists/out_real.txt --suffix _$v; done
python3 $S/extract_subcortical_HO.py $HO $V2/SCA_ROIS_v2_alt $V2/lists/out_alt.txt
python3 $S/extract_subcortical_HO.py $HO $V2/seeds_cfg $V2/lists/out_nullc.txt
python3 $S/extract_subcortical_HO.py $HO $V2/seeds_cfg $V2/lists/out_nullc.txt --suffix _signed
python3 $S/extract_subcortical_HO.py $HO $V2/SCA_ROIS_v2_N428 $V2/lists/out_real_N428.txt
python3 $S/extract_subcortical_HO.py $HO $V2/SCA_ROIS_v2_N428 $V2/lists/out_real_N428.txt --suffix _signed
log "DONE job 2"
