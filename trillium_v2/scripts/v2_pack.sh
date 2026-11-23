#!/bin/bash
#SBATCH --account=def-ACCOUNT
#SBATCH --job-name=v2_pack
#SBATCH --output=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --error=/scratch/USERNAME/logs/%x_%j.out
#SBATCH --chdir=/scratch/USERNAME
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=2
#SBATCH --time=01:00:00
# Dataset v2, job 3 of 3: control check against v1 (unchanged studies) + per-set N + tarball of the read-outs for the Mac.
set -uo pipefail
BASE=/scratch/USERNAME/bipolar_network_meta_analysis; V2=$BASE/v2; S=$V2/scripts; LOGS=$V2/logs
module load StdEnv/2023 python scipy-stack
python3 $S/check_unchanged_identity.py $V2/SCA_ROIS_v2 $BASE/HCP_rsfc/SCA_ROIS NUMPY_ $V2/lists/unchanged_sets.txt $V2/lists/run_real.txt | tee $V2/lists/control_check_unchanged.txt
# the same for the relocated seeds of the three control studies (v1 relocated seeds: null_check/seeds_cfg; v1 read-outs: HCP_rsfc/SCA_ROIS/NULLC<r>_<study>)
for s in $(cat $V2/lists/controls_real.txt); do for r in $(seq 1 20); do echo NULLC${r}_$s; done; done > $V2/lists/control_nullc.txt
python3 $S/check_unchanged_identity.py $V2/seeds_cfg $BASE/HCP_rsfc/SCA_ROIS "" $V2/lists/unchanged_nullc.txt $V2/lists/control_nullc.txt $BASE/null_check/seeds_cfg | tee $V2/lists/control_check_nullc.txt
python3 - <<'PY'
import re, glob, csv
V2='/scratch/USERNAME/bipolar_network_meta_analysis/v2'; rows=[]
for f in sorted(glob.glob(f'{V2}/logs/combine_*.log')):
    txt=open(f).read(); N=int(re.search(r'N=(\d+)', txt).group(1)); drop={}
    m=re.search(r"sets with dropped participants: \{(.*)\}", txt)
    if m: drop={k.strip().strip("'"): int(v) for k,v in re.findall(r"'([^']+)': (\d+)", m.group(1))}
    for s in open(f.replace('/logs/combine_','/lists/out_').replace('.log','.txt')).read().split(): rows.append((f.split('combine_')[1][:-4], s, N-drop.get(s,0), drop.get(s,0)))
with open(f'{V2}/lists/per_set_N.csv','w') as fh: w=csv.writer(fh); w.writerow(['run','set','N','n_dropped']); w.writerows(rows)
ex=[r[1] for r in rows if r[0]!='real_N428' and r[2]<400]; open(f'{V2}/lists/exclude_sets_v2.txt','w').write('\n'.join(ex)+('\n' if ex else ''))
print('sets with N < 400:', ex)
PY
# ---- copy the v1 (N = 424, df 423) read-outs of every unchanged set into the v2 tree, so the Mac receives one complete set
ROI1=$BASE/HCP_rsfc/SCA_ROIS; RO='*.txt'
for s in $(cat $V2/lists/reuse_real.txt); do mkdir -p $V2/SCA_ROIS_v2/$s; cp $ROI1/NUMPY_$s/$RO $V2/SCA_ROIS_v2/$s/ 2>/dev/null || echo "MISSING v1 read-outs: NUMPY_$s"; for r in $(seq 1 20); do mkdir -p $V2/seeds_cfg/NULLC${r}_$s; cp $ROI1/NULLC${r}_$s/$RO $V2/seeds_cfg/NULLC${r}_$s/ 2>/dev/null || echo "MISSING v1 read-outs: NULLC${r}_$s"; done; done
for s in $(cat $V2/lists/reuse_alt.txt); do mkdir -p $V2/SCA_ROIS_v2_alt/$s; cp $ROI1/NUMPY_$s/$RO $V2/SCA_ROIS_v2_alt/$s/ 2>/dev/null || echo "MISSING v1 read-outs: NUMPY_$s"; done
for s in $(cat $V2/lists/reuse_real.txt); do mkdir -p $V2/SCA_ROIS_v2_N428/$s; cp $ROI1/$s/$RO $V2/SCA_ROIS_v2_N428/$s/ 2>/dev/null || echo "MISSING v1 N428 read-outs: $s"; done
echo "sets in tree: real $(ls -d $V2/SCA_ROIS_v2/*/ | wc -l) (expect 119), alt $(ls -d $V2/SCA_ROIS_v2_alt/*/ | wc -l) (expect 50), relocated $(ls -d $V2/seeds_cfg/NULLC*/ | wc -l) (expect 2380), N428 $(ls -d $V2/SCA_ROIS_v2_N428/*/ | wc -l) (expect 119)"
echo "read-out files per real set (lh.zstats.txt present): $(ls $V2/SCA_ROIS_v2/*/lh.zstats.txt | wc -l) of 119; relocated: $(ls $V2/seeds_cfg/NULLC*/lh.zstats.txt | wc -l) of 2380"
cd $BASE && find v2/SCA_ROIS_v2 v2/SCA_ROIS_v2_alt v2/SCA_ROIS_v2_N428 v2/seeds_cfg \( -name '*.txt' -o -name 'manifest_*.csv' \) > $V2/lists/readout_files.txt
tar czf $V2/v2_readouts_$(date +%Y%m%d).tgz v2/lists v2/logs -T $V2/lists/readout_files.txt && ls -la $V2/v2_readouts_*.tgz
echo DONE
