#!/bin/bash
# Re-run the whole CBNM statistics on the N = 424 connectome (four artefact participants excluded), on the Spark.
# 1. build the four N = 424 merged CSVs from 00_raw_data/SCA_ROIS_N424/NUMPY_<study>/ (clinical columns unchanged)
# 2. back up the N = 428 CSVs and every result folder to 03_final_results/backup_pre_N424_<date>/
# 3. install the N = 424 CSVs under the canonical names and re-run step 7 (4 variants) + RUN_ALL_REVISION + D2 global + C alt-radius
set -e
ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"       # package root (script lives in 01_scripts/step7_meta_analysis/01_extract_zstats/)
source "$ROOT/venv/bin/activate"
R="$ROOT/03_final_results"; SCA="$ROOT/00_raw_data/SCA_ROIS_N424"; SV="$ROOT/00_raw_data/literature/revision_inputs/seed_volume_by_study.csv"
REV="$ROOT/01_scripts/step7_meta_analysis/04_revision"
[ -d "$SCA" ] || { echo "missing $SCA — rsync the NUMPY_* folders first"; exit 1; }
[ "$(ls -d $SCA/NUMPY_* | wc -l)" -ge 125 ] || { echo "expected >=125 NUMPY_* folders in $SCA"; exit 1; }
BK="$R/backup_pre_N424_$(date +%Y%m%d)"; mkdir -p "$BK"
mkdir -p "$R/N424"; python3 "$ROOT/01_scripts/step7_meta_analysis/01_extract_zstats/build_N424_inputs.py" --sca-dir "$SCA" --results "$R" --outdir "$R/N424" | tee "$R/N424/build_N424.log"
for v in "" _pos _neg _signed; do f="$R/merged_zstats_clinical_with_thal${v}.csv"; cp -n "$f" "$BK/"; cp "$R/N424/merged_zstats_clinical_with_thal${v}.csv" "$f"; done
for v in "" _pos _neg _signed; do cp -rn "$R/meta_analysis_results_with_thal_${v:-combined}" "$BK/" 2>/dev/null || true; done
for d in revision_B_between_network revision_C_seed_extent revision_C_seed_extent_4mm revision_C_seed_extent_parcel revision_D_table3 revision_E_direction revision_G_heterogeneity; do cp -rn "$R/$d" "$BK/" 2>/dev/null || true; done
cd "$ROOT/01_scripts/step7_meta_analysis/03_meta_analysis"
python3 cbnm_meta_v2_thal.py --input "$R/merged_zstats_clinical_with_thal.csv" --outdir "$R/meta_analysis_results_with_thal_combined" --loso --nos-sensitivity
for v in pos neg signed; do python3 cbnm_meta_v2_thal.py --input "$R/merged_zstats_clinical_with_thal_${v}.csv" --outdir "$R/meta_analysis_results_with_thal_${v}" --loso --nos-sensitivity; done
bash "$REV/RUN_ALL_REVISION.sh"
cd "$REV"
[ -f D2_global_contrast.py ] && python3 D2_global_contrast.py --input "$R/merged_zstats_clinical_with_thal.csv" --seed-volume "$SV" --outdir "$R/revision_D_table3" --n-perm 100000 --seed 42
# alt-radius inputs: the 52 CT sensitivity seed sets (_4mm/_parcel) were also re-run at N = 424 (NUMPY_<study>_4mm / _parcel);
# expose them under the names C_build_alt_inputs.py expects, swap the CT rows, blank the (mislabelled) subcortical columns as before
if [ -f C_build_alt_inputs.py ]; then
  ALT="$ROOT/00_raw_data/SCA_ROIS_sensitivity_N424"; mkdir -p "$ALT"
  for p in "$SCA"/NUMPY_*_4mm "$SCA"/NUMPY_*_parcel; do ln -sfn "$p" "$ALT/$(basename "$p" | sed 's/^NUMPY_//')"; done
  [ "$(ls "$ALT" | wc -l)" -eq 52 ] || { echo "expected 52 alt-radius folders, found $(ls "$ALT" | wc -l)"; exit 1; }
  python3 C_build_alt_inputs.py --sca-dir "$ALT" --primary "$R/merged_zstats_clinical_with_thal.csv" --outdir "$R"
  BL="$ROOT/01_scripts/step7_meta_analysis/01_extract_zstats/blank_alt_subcortical.py"
  for s in ct4mm ctparcel; do python3 "$BL" "$R/merged_zstats_clinical_with_thal_$s.csv" "$R/merged_zstats_clinical_with_thal_$s.csv"; done
  python3 C_seed_extent.py --input "$R/merged_zstats_clinical_with_thal.csv" --alt-input "$R/merged_zstats_clinical_with_thal_ct4mm.csv" --seed-volume "$SV" --outdir "$R/revision_C_seed_extent_4mm" --n-boot 10000
  python3 C_seed_extent.py --input "$R/merged_zstats_clinical_with_thal.csv" --alt-input "$R/merged_zstats_clinical_with_thal_ctparcel.csv" --seed-volume "$SV" --outdir "$R/revision_C_seed_extent_parcel" --n-boot 10000
fi
echo "N424 RE-RUN COMPLETE — N = 428 backups in $BK"
