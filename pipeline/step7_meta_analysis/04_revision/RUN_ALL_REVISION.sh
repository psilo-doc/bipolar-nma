#!/bin/bash
# Run every revision analysis (D, B, C, E, G) from the package root. Assumes RUN_REV1.sh has rebuilt the merged CSVs.
set -e
ROOT="$(cd "$(dirname "$0")/../../.." && pwd)"
source "$ROOT/venv/bin/activate"
cd "$ROOT/01_scripts/step7_meta_analysis/04_revision"
R="$ROOT/03_final_results"; SV="$ROOT/00_raw_data/literature/revision_inputs/seed_volume_by_study.csv"; IN="$R/merged_zstats_clinical_with_thal.csv"
NPERM=${NPERM:-100000}; NBOOT=${NBOOT:-10000}
echo "== D Table 3 permutation";   python3 D_table3_permutation.py   --input "$IN" --seed-volume "$SV" --outdir "$R/revision_D_table3"      --n-perm $NPERM --seed 42
echo "== B between-network";       python3 B_between_network.py      --input "$IN" --outdir "$R/revision_B_between_network" --n-boot $NBOOT
echo "== C seed extent";           python3 C_seed_extent.py          --input "$IN" --seed-volume "$SV" --outdir "$R/revision_C_seed_extent" --n-boot $NBOOT
echo "== E direction";             python3 E_direction.py            --combined "$IN" --pos "$R/merged_zstats_clinical_with_thal_pos.csv" --neg "$R/merged_zstats_clinical_with_thal_neg.csv" --signed "$R/merged_zstats_clinical_with_thal_signed.csv" --outdir "$R/revision_E_direction" --n-boot $NBOOT
echo "== G heterogeneity/metareg"; python3 G_heterogeneity_metareg.py --input "$IN" --seed-volume "$SV" --outdir "$R/revision_G_heterogeneity" --n-perm $NPERM --n-boot $NBOOT
echo "ALL DONE -> $R/revision_*"
