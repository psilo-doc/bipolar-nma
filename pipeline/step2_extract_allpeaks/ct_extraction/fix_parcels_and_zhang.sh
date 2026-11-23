#!/bin/bash
# (1) add thalamus (Harvard-Oxford labels 4/15, as in the 8-mm script) to the full-parcel generator and regenerate parcels
# (2) restore Zhang_W_2023 (final study, absent from Trillium's old list) to both sensitivity sets
set -e
BASE="${PROJECT_ROOT}"
HERE="$BASE/01_scripts/step2_extract_allpeaks/ct_extraction"; ROOT="$BASE/02_peak_outputs/ct_studies/sensitivity_analysis"; GEN="$ROOT/_generated_scripts"
TEMPLATE="$BASE/01_scripts/step3_dual_regression/submit_script.sh"; LIST="${1:?path to ct_studies_8mm.txt}"
NOT_FINAL="Begemann_2021 Duo_2022 Hartberg_2011 Oertel-Knochel_2015 Zak_2019"
grep -qx Zhang_W_2023 "$LIST" || echo Zhang_W_2023 >> "$LIST"
# --- (1) parcel generator with thalamus
sed -e "s|^OUTPUT_DIR <- .*|OUTPUT_DIR <- \"$ROOT/full_parcels\"|" -e "s|^BASE_DIR <- .*|BASE_DIR <- \"$BASE\"|" \
    -e 's|^  region <- gsub("^l_", "left_", region)|  region <- gsub("thalamus[ _]proper", "thalamus", region)\n  region <- gsub("^l_", "left_", region)|' \
    -e 's|^  cmds <- cmds\[!is.na(cmds)\]|  cmds <- cmds[!is.na(cmds)]\n  HO <- "/usr/local/fsl/data/atlases/HarvardOxford/HarvardOxford-sub-maxprob-thr25-2mm.nii.gz"  # thalamus, as in the 8-mm script\n  cmds <- c(cmds, sprintf("fslmaths %s -thr 3.5 -uthr 4.5 -bin \\"left thalamus.nii.gz\\"", shQuote(HO)), sprintf("fslmaths %s -thr 14.5 -uthr 15.5 -bin \\"right thalamus.nii.gz\\"", shQuote(HO)))|' \
    "$HERE/old/extract_ct_full_parcels.R" > "$GEN/extract_ct_full_parcels_sens.R"
grep -q "right thalamus" "$GEN/extract_ct_full_parcels_sens.R" && grep -q "thalamus\[ _\]proper" "$GEN/extract_ct_full_parcels_sens.R" || { echo "ABORT: thalamus patch failed"; exit 1; }
rm -rf "$ROOT/full_parcels"
echo "== regenerating full parcels (with thalamus)"; Rscript "$GEN/extract_ct_full_parcels_sens.R" > "$GEN/log_fullparcels.txt" 2>&1 || { tail -20 "$GEN/log_fullparcels.txt"; exit 1; }
# --- (2) finalise parcels; restore Zhang_W_2023 to the 4-mm set
finalize () { local out="$ROOT/$1"; mkdir -p "$out/_not_in_final_set"
  for d in "$out"/*/; do s=$(basename "$d"); case "$s" in documentation|_not_in_final_set|*_$2) continue;; esac
    if grep -qx "$s" "$LIST" && ! echo " $NOT_FINAL " | grep -q " $s "; then mv "$out/$s" "$out/${s}_$2"; else mv "$out/$s" "$out/_not_in_final_set/$s"; fi; done
  for d in "$out"/*_$2/; do s=$(basename "$d"); cp "$TEMPLATE" "$d/scinet_SCAsubmit.sh"; sed -i '' "s/STUDYNAME/$s/g" "$d/scinet_SCAsubmit.sh"; done
  echo "   $1: $(ls -d "$out"/*_$2 | wc -l | tr -d ' ') studies ready (expect 26)"; }
finalize full_parcels parcel
Z="$ROOT/centroid_4mm_spheres"; [ -d "$Z/_not_in_final_set/Zhang_W_2023" ] && mv "$Z/_not_in_final_set/Zhang_W_2023" "$Z/Zhang_W_2023_4mm" && cp "$TEMPLATE" "$Z/Zhang_W_2023_4mm/scinet_SCAsubmit.sh" && sed -i '' "s/STUDYNAME/Zhang_W_2023_4mm/g" "$Z/Zhang_W_2023_4mm/scinet_SCAsubmit.sh"
echo "   centroid_4mm_spheres: $(ls -d "$Z"/*_4mm | wc -l | tr -d ' ') studies ready (expect 26)"
echo "   thalamus check — Li_2023_parcel unmatched regions: $(cat "$ROOT/full_parcels/Li_2023_parcel/unmatched_regions.txt" 2>/dev/null | tr '\n' ' ' || echo none)"
