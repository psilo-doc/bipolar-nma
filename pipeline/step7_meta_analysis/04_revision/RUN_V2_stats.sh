#!/bin/bash
# D3: step-7 revision analyses on the dataset-v2 merged tables (run from the project root; python3 with numpy/pandas/scipy/statsmodels).
# Outputs go to the canonical 03_final_results/revision_* folders (rev-1 copies frozen in 03_final_results/_v1_rev1_frozen_2026-11-17/).
set -e
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"; cd "$ROOT"
REV="$ROOT/04_manuscript/NatureMH/Revision_One/revision_1/code_package_2026-11-11/pipeline/step7_meta_analysis/04_revision"
R="$ROOT/03_final_results"; SV="$ROOT/00_raw_data/literature/revision_inputs_v2/seed_volume_by_study_for_pipeline.csv"; IN="$R/merged_zstats_clinical_with_thal.csv"
ALT="$ROOT/00_raw_data/SCA_ROIS_v2_readouts/recomputed/v2/SCA_ROIS_v2_alt"; LOG="$R/_v2_run_logs"; mkdir -p "$LOG"
NPERM=${NPERM:-100000}; NBOOT=${NBOOT:-10000}
cd "$REV"
echo "== B between-network";       python3 B_between_network.py      --input "$IN" --outdir "$R/revision_B_between_network" --n-boot $NBOOT          > "$LOG/B.log" 2>&1
echo "== C seed extent";           python3 C_seed_extent.py          --input "$IN" --seed-volume "$SV" --outdir "$R/revision_C_seed_extent" --n-boot $NBOOT > "$LOG/C.log" 2>&1
echo "== E direction";             python3 E_direction.py            --combined "$IN" --pos "$R/merged_zstats_clinical_with_thal_pos.csv" --neg "$R/merged_zstats_clinical_with_thal_neg.csv" --signed "$R/merged_zstats_clinical_with_thal_signed.csv" --outdir "$R/revision_E_direction" --n-boot $NBOOT > "$LOG/E.log" 2>&1
echo "== C alt-radius inputs";     python3 C_build_alt_inputs.py --sca-dir "$ALT" --primary "$IN" --outdir "$R" > "$LOG/C_alt_build.log" 2>&1
for s in ct4mm ctparcel; do python3 blank_alt_subcortical.py "$R/merged_zstats_clinical_with_thal_$s.csv" "$R/merged_zstats_clinical_with_thal_$s.csv" >> "$LOG/C_alt_build.log" 2>&1; done
echo "== C seed extent (4 mm)";    python3 C_seed_extent.py --input "$IN" --alt-input "$R/merged_zstats_clinical_with_thal_ct4mm.csv"    --seed-volume "$SV" --outdir "$R/revision_C_seed_extent_4mm"    --n-boot $NBOOT > "$LOG/C_4mm.log" 2>&1
echo "== C seed extent (parcel)";  python3 C_seed_extent.py --input "$IN" --alt-input "$R/merged_zstats_clinical_with_thal_ctparcel.csv" --seed-volume "$SV" --outdir "$R/revision_C_seed_extent_parcel" --n-boot $NBOOT > "$LOG/C_parcel.log" 2>&1
echo "== D Table 3 permutation";   python3 D_table3_permutation.py   --input "$IN" --seed-volume "$SV" --outdir "$R/revision_D_table3" --n-perm $NPERM --seed 42 > "$LOG/D.log" 2>&1
echo "== D2 global contrast";      python3 D2_global_contrast.py     --input "$IN" --seed-volume "$SV" --outdir "$R/revision_D_table3" --n-perm $NPERM --seed 42 > "$LOG/D2.log" 2>&1
echo "== G heterogeneity/metareg"; python3 G_heterogeneity_metareg.py --input "$IN" --seed-volume "$SV" --outdir "$R/revision_G_heterogeneity" --n-perm $NPERM --n-boot $NBOOT > "$LOG/G.log" 2>&1
echo "ALL DONE -> $R/revision_*"
