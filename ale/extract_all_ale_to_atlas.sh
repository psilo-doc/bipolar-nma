#!/usr/bin/env bash
set -euo pipefail

# ==============================
# Extract ROI means for ALL ALE runs
# ==============================

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(dirname "$SCRIPT_DIR")"

source "$ROOT_DIR/venv/bin/activate"
cd "$ROOT_DIR"

ATLAS="atlases/HCPMMP1_MNI152_2mm_resamp.nii.gz"
LABELS="atlases/HCPMMP1_labels.tsv"
ATLAS_NAME="HCPMMP1"
ZMAP_NAME="ale_zmap_voxel_fwe.nii.gz"

for ALE_ROOT in ale_results_*; do
  if [[ ! -d "$ALE_ROOT" ]]; then
    continue
  fi

  echo "======================================"
  echo "Extracting ROI means for: $ALE_ROOT"
  echo "======================================"

  python scripts/extract_ale_to_atlas_all_runs.py \
    --ale-root "$ALE_ROOT" \
    --atlas "$ATLAS" \
    --labels "$LABELS" \
    --id-col roi_id \
    --name-col roi_name \
    --atlas-name "$ATLAS_NAME" \
    --zmap-name "$ZMAP_NAME" \
    --prefix ale \
    --write-master \
    --skip-existing
done

echo "======================================"
echo "ROI extraction completed for ALL ALE roots"
echo "======================================"
