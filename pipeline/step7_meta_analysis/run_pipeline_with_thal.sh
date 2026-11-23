#!/bin/bash
# ============================================================================
# FULL META-ANALYSIS PIPELINE — WITH THALAMUS REPLACEMENTS
# ============================================================================
# This script runs the complete meta-analysis pipeline using the _thal
# versions of studies where available (9 studies total):
#   - Adler_2007_thal, Haldane_2008_thal, Lee_2020_thal,
#     Li_2023_thal, Lochhead_2004_optimized_thal, rimol_2010_thal,
#     Rossi_2013_thal, Sani_2016_thal, Song_2020_thal
#
# Steps:
#   1. Extract z-stats (4 connectivity variants)
#   2. Merge with clinical + ROB data
#   3. Run meta-analysis with LOSO and NOS sensitivity
#
# Usage: bash run_pipeline_with_thal.sh
# ============================================================================

set -e

BASE_DIR="$(cd "$(dirname "$0")/../.." && pwd)"
EXTRACT_DIR="$BASE_DIR/01_scripts/step7_meta_analysis/01_extract_zstats"
MERGE_DIR="$BASE_DIR/01_scripts/step7_meta_analysis/02_merge_clinical"
META_DIR="$BASE_DIR/01_scripts/step7_meta_analysis/03_meta_analysis"
RESULTS_DIR="$BASE_DIR/03_final_results"

echo "============================================================"
echo "STEP 1: Extract z-stats (with thalamus replacements)"
echo "============================================================"
cd "$EXTRACT_DIR"

python3 extract_parcel_zstats_with_thal.py
python3 extract_parcel_zstats_with_thal.py --suffix _pos
python3 extract_parcel_zstats_with_thal.py --suffix _neg
python3 extract_parcel_zstats_with_thal.py --suffix _signed

echo ""
echo "============================================================"
echo "STEP 2: Merge with clinical data"
echo "============================================================"
cd "$MERGE_DIR"

python3 merge_zstats_with_clinical_with_thal.py
python3 merge_zstats_with_clinical_with_thal.py --suffix pos
python3 merge_zstats_with_clinical_with_thal.py --suffix neg
python3 merge_zstats_with_clinical_with_thal.py --suffix signed

echo ""
echo "============================================================"
echo "STEP 3: Run meta-analysis (all 4 variants)"
echo "============================================================"
cd "$META_DIR"

# Combined (no suffix in merge output filename)
echo ""
echo "--- Running: combined ---"
python3 cbnm_meta_v2_thal.py \
  --input "$RESULTS_DIR/merged_zstats_clinical_with_thal.csv" \
  --outdir "$RESULTS_DIR/meta_analysis_results_with_thal_combined" \
  --loso --nos-sensitivity

# Pos, neg, signed
for variant in pos neg signed; do
  echo ""
  echo "--- Running: $variant ---"
  python3 cbnm_meta_v2_thal.py \
    --input "$RESULTS_DIR/merged_zstats_clinical_with_thal_${variant}.csv" \
    --outdir "$RESULTS_DIR/meta_analysis_results_with_thal_${variant}" \
    --loso --nos-sensitivity
done

echo ""
echo "============================================================"
echo "PIPELINE COMPLETE"
echo "============================================================"
echo "Results saved to:"
echo "  $RESULTS_DIR/meta_analysis_results_with_thal_combined/"
echo "  $RESULTS_DIR/meta_analysis_results_with_thal_pos/"
echo "  $RESULTS_DIR/meta_analysis_results_with_thal_neg/"
echo "  $RESULTS_DIR/meta_analysis_results_with_thal_signed/"
