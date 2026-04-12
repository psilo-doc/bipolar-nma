#!/usr/bin/env bash
set -euo pipefail

# ==============================
# Master ALE run script
# - Overall ALE (main_analysis==1, no subgroups)
# - Main-analysis-only subgroups
# - Subtype-analysis-only subgroups
# ==============================

# Activate environment
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(dirname "$SCRIPT_DIR")"
source "$ROOT_DIR/venv/bin/activate"
cd "$ROOT_DIR"

# Optimize for ARM architecture
export OPENBLAS_NUM_THREADS=1
export OPENBLAS_CORETYPE=ARMV8

INPUT="coordinates_for_nimare_with_subgroups.csv"
NCORES=20  # Use all 20 cores on your ARM system
NITERS=10000
MINSTUDIES=5

echo "======================================"
echo "Running ALE: OVERALL (MAIN-ONLY, NO SUBGROUPS)"
echo "======================================"

# Overall ALE: main_analysis == 1, no subgrouping
python scripts/run_ale_with_subgroups.py \
  --input "$INPUT" \
  --outdir ale_results_overall_mainonly \
  --use-main-only \
  --n-cores $NCORES \
  --n-iters $NITERS

echo "======================================"
echo "Running ALE: MAIN-ANALYSIS-ONLY GROUPS"
echo "======================================"

# Age (2-bin)
python scripts/run_ale_with_subgroups.py \
  --input "$INPUT" \
  --outdir ale_results_age40 \
  --subgroup-col _Age40Group \
  --use-main-only \
  --min-studies $MINSTUDIES \
  --n-cores $NCORES \
  --n-iters $NITERS

# Age (3-bin)
python scripts/run_ale_with_subgroups.py \
  --input "$INPUT" \
  --outdir ale_results_age3 \
  --subgroup-col _Age3Group \
  --use-main-only \
  --min-studies $MINSTUDIES \
  --n-cores $NCORES \
  --n-iters $NITERS

# Mood state recruited
python scripts/run_ale_with_subgroups.py \
  --input "$INPUT" \
  --outdir ale_results_mood_state \
  --subgroup-col _MoodStateGroup \
  --use-main-only \
  --min-studies $MINSTUDIES \
  --n-cores $NCORES \
  --n-iters $NITERS

# Predominant mood
python scripts/run_ale_with_subgroups.py \
  --input "$INPUT" \
  --outdir ale_results_pred_mood \
  --subgroup-col _PredMoodGroup \
  --use-main-only \
  --min-studies $MINSTUDIES \
  --n-cores $NCORES \
  --n-iters $NITERS

echo "======================================"
echo "Running ALE: SUBTYPE-ANALYSIS-ONLY GROUPS"
echo "======================================"

# BD1 / BD2 / Combined
python scripts/run_ale_with_subgroups.py \
  --input "$INPUT" \
  --outdir ale_results_bdtype \
  --subgroup-col _BDTypeGroup123 \
  --use-subtype-only \
  --min-studies $MINSTUDIES \
  --n-cores $NCORES \
  --n-iters $NITERS

# BD1 vs Other
python scripts/run_ale_with_subgroups.py \
  --input "$INPUT" \
  --outdir ale_results_bdtype_other \
  --subgroup-col _BDTypeGroupOther \
  --use-subtype-only \
  --min-studies $MINSTUDIES \
  --n-cores $NCORES \
  --n-iters $NITERS

echo "======================================"
echo "ALL ALE RUNS COMPLETED SUCCESSFULLY"
echo "======================================"

echo ""
echo "======================================"
echo "POST-PROCESSING: Cluster reports"
echo "======================================"

for zmap in $(find ale_results_* -name "ale_zmap_cluster_fwe_size.nii.gz"); do
  outdir=$(dirname "$zmap")
  echo "  Extracting clusters: $outdir"
  python scripts/report_clusters.py --zmap "$zmap" --out "$outdir/clusters_report.csv" 2>/dev/null || echo "  (no clusters found in $outdir)"
done

echo ""
echo "======================================"
echo "POST-PROCESSING: ROI extraction (cluster-level FWE)"
echo "======================================"

ATLAS="atlases/HCPMMP1_MNI152_2mm_resamp.nii.gz"
LABELS="atlases/HCPMMP1_labels.tsv"

for ALE_ROOT in ale_results_*; do
  if [[ ! -d "$ALE_ROOT" ]]; then continue; fi
  echo "  Extracting ROIs: $ALE_ROOT"
  python scripts/extract_ale_to_atlas_all_runs.py \
    --ale-root "$ALE_ROOT" \
    --atlas "$ATLAS" \
    --labels "$LABELS" \
    --id-col roi_id \
    --name-col roi_name \
    --atlas-name HCPMMP1 \
    --zmap-name ale_zmap_cluster_fwe_size.nii.gz \
    --prefix ale \
    --write-master
done

echo ""
echo "======================================"
echo "POST-PROCESSING: Summary tables"
echo "======================================"

python scripts/summarize_ale_runs.py --root . --out ale_all_runs_summary.csv

python -c "
import pandas as pd
from pathlib import Path
root = Path('.')
roi_files = list(root.glob('ale_results_*/**/ale_HCPMMP1_meanz.csv'))
results = []
for roi_file in sorted(roi_files):
    df = pd.read_csv(roi_file)
    convergent = df[df['mean_z'] > 0]
    for _, row in convergent.iterrows():
        results.append({
            'ale_root': str(roi_file.parts[0]),
            'run_dir': str(roi_file.parent),
            'roi_name': row['roi_name'],
            'mean_z': row['mean_z'],
            'n_voxels': row.get('n_voxels', '')
        })
out = pd.DataFrame(results)
out.to_csv('convergent_regions_all.csv', index=False)
print(f'[OK] Wrote {len(out)} convergent regions to convergent_regions_all.csv')
"

echo ""
echo "======================================"
echo "POST-PROCESSING: NOS sensitivity analysis"
echo "======================================"

python scripts/nos_sensitivity_ale.py \
  --input "$INPUT" \
  --ale-dir ale_results_overall_mainonly/overall \
  --atlas "$ATLAS" \
  --labels "$LABELS" \
  --out nos_sensitivity_results \
  --use-main-only

echo ""
echo "======================================"
echo "FULL PIPELINE COMPLETE"
echo "======================================"

