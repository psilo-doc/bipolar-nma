#!/bin/bash
# Dataset v2 — CBNM statistics on the Spark (same venv as the rev-1 runs). Run from inside the unpacked folder:  bash RUN_V2_SPARK.sh
# Inputs (built on the Mac, 18 Nov 2026 (after the Adler_2007_thal and Woo_2021_all seed corrections and the 18 Nov NOS/clinical edits)): the six merged tables in 03_final_results/, seed_volume_by_study_for_pipeline.csv (v2).
set -e
ROOT="$(cd "$(dirname "$0")" && pwd)"; cd "$ROOT"
source <path to the analysis venv>/bin/activate
R="$ROOT/03_final_results"; SV="$ROOT/00_raw_data/literature/revision_inputs_v2/seed_volume_by_study_for_pipeline.csv"; IN="$R/merged_zstats_clinical_with_thal.csv"
LOG="$R/_logs"; mkdir -p "$LOG"; NPERM=${NPERM:-100000}; NBOOT=${NBOOT:-10000}
md5sum $R/merged_zstats_clinical_with_thal*.csv $SV | tee "$LOG/input_md5.txt"
cd "$ROOT/01_scripts/step7_meta_analysis/03_meta_analysis"
echo "== step 7 combined"; python3 cbnm_meta_v2_thal.py --input "$R/merged_zstats_clinical_with_thal.csv" --outdir "$R/meta_analysis_results_with_thal_combined" --loso --nos-sensitivity > "$LOG/cbnm_combined.log" 2>&1
for v in pos neg signed; do echo "== step 7 $v"; python3 cbnm_meta_v2_thal.py --input "$R/merged_zstats_clinical_with_thal_$v.csv" --outdir "$R/meta_analysis_results_with_thal_$v" --loso --nos-sensitivity > "$LOG/cbnm_$v.log" 2>&1; done
cd "$ROOT/01_scripts/step7_meta_analysis/04_revision"
echo "== B";  python3 B_between_network.py      --input "$IN" --outdir "$R/revision_B_between_network" --n-boot $NBOOT > "$LOG/B.log" 2>&1
echo "== C";  python3 C_seed_extent.py          --input "$IN" --seed-volume "$SV" --outdir "$R/revision_C_seed_extent" --n-boot $NBOOT > "$LOG/C.log" 2>&1
echo "== C 4mm";    python3 C_seed_extent.py --input "$IN" --alt-input "$R/merged_zstats_clinical_with_thal_ct4mm.csv"    --seed-volume "$SV" --outdir "$R/revision_C_seed_extent_4mm"    --n-boot $NBOOT > "$LOG/C_4mm.log" 2>&1
echo "== C parcel"; python3 C_seed_extent.py --input "$IN" --alt-input "$R/merged_zstats_clinical_with_thal_ctparcel.csv" --seed-volume "$SV" --outdir "$R/revision_C_seed_extent_parcel" --n-boot $NBOOT > "$LOG/C_parcel.log" 2>&1
echo "== E";  python3 E_direction.py            --combined "$IN" --pos "$R/merged_zstats_clinical_with_thal_pos.csv" --neg "$R/merged_zstats_clinical_with_thal_neg.csv" --signed "$R/merged_zstats_clinical_with_thal_signed.csv" --outdir "$R/revision_E_direction" --n-boot $NBOOT > "$LOG/E.log" 2>&1
echo "== D (100k permutations)";  python3 D_table3_permutation.py   --input "$IN" --seed-volume "$SV" --outdir "$R/revision_D_table3" --n-perm $NPERM --seed 42 > "$LOG/D.log" 2>&1
echo "== D2"; python3 D2_global_contrast.py     --input "$IN" --seed-volume "$SV" --outdir "$R/revision_D_table3" --n-perm $NPERM --seed 42 > "$LOG/D2.log" 2>&1
echo "== G";  python3 G_heterogeneity_metareg.py --input "$IN" --seed-volume "$SV" --outdir "$R/revision_G_heterogeneity" --n-perm $NPERM --n-boot $NBOOT > "$LOG/G.log" 2>&1
echo "ALL DONE: rsync $R/ back to the Mac (03_final_results/_spark_v2_results/)"
