#!/bin/bash
# Re-run everything downstream of the subcortical fix, on the Spark, inside the Git repo.
# Steps: fix the 12 subcortical columns in the 4 merged CSVs (in place; originals backed up),
#        re-run the submitted step-7 meta-analysis for all 4 variants, then the revision analyses (D 100k, B, C, E, G).
set -e
ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"       # package root
source "$ROOT/venv/bin/activate"
R="$ROOT/03_final_results"; SCA="$ROOT/00_raw_data/SCA_ROIS"
ATLAS="$ROOT/atlases/HarvardOxford-sub-maxprob-thr25-2mm.nii.gz"; [ -f "$ATLAS" ] || ATLAS="$HOME/nilearn_data/fsl/data/atlases/HarvardOxford/HarvardOxford-sub-maxprob-thr25-2mm.nii.gz"
[ -f "$ATLAS" ] || { echo "atlas not found: $ATLAS"; exit 1; }
mkdir -p "$ROOT/00_raw_data/atlases" && cp -n "$ATLAS" "$ROOT/00_raw_data/atlases/"
BK="$R/backup_pre_subcortical_fix_$(date +%Y%m%d)"; mkdir -p "$BK"
for v in "" _pos _neg _signed; do
  f="$R/merged_zstats_clinical_with_thal${v}.csv"; cp -n "$f" "$BK/"
  python3 "$ROOT/01_scripts/step7_meta_analysis/01_extract_zstats/fix_subcortical_columns_HO.py" --atlas "$ATLAS" --sca "$SCA" --merged "$f" --suffix "$v" --inplace
done
for v in "" _pos _neg _signed; do
  cp -rn "$R/meta_analysis_results_with_thal_${v:-combined}" "$BK/" 2>/dev/null || true
done
cd "$ROOT/01_scripts/step7_meta_analysis/03_meta_analysis"
python3 cbnm_meta_v2_thal.py --input "$R/merged_zstats_clinical_with_thal.csv" --outdir "$R/meta_analysis_results_with_thal_combined" --loso --nos-sensitivity
for v in pos neg signed; do
  python3 cbnm_meta_v2_thal.py --input "$R/merged_zstats_clinical_with_thal_${v}.csv" --outdir "$R/meta_analysis_results_with_thal_${v}" --loso --nos-sensitivity
done
for d in revision_B_between_network revision_C_seed_extent revision_D_table3 revision_E_direction revision_G_heterogeneity; do cp -rn "$R/$d" "$BK/" 2>/dev/null || true; done
bash "$ROOT/01_scripts/step7_meta_analysis/04_revision/RUN_ALL_REVISION.sh"
echo "SUBCORTICAL FIX COMPLETE — backups in $BK"
