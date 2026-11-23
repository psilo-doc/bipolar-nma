#!/bin/bash
# Resume after the full-parcel step failed: regenerate full parcels (fixed BASE_DIR), finalise both sets, prune non-final studies.
set -e
BASE="${PROJECT_ROOT}"
HERE="$BASE/01_scripts/step2_extract_allpeaks/ct_extraction"; ROOT="$BASE/02_peak_outputs/ct_studies/sensitivity_analysis"; GEN="$ROOT/_generated_scripts"
TEMPLATE="$BASE/01_scripts/step3_dual_regression/submit_script.sh"; LIST="${1:?path to ct_studies_8mm.txt}"
NOT_FINAL="Begemann_2021 Duo_2022 Hartberg_2011 Oertel-Knochel_2015 Zak_2019"
sed -e "s|^OUTPUT_DIR <- .*|OUTPUT_DIR <- \"$ROOT/full_parcels\"|" -e "s|^BASE_DIR <- .*|BASE_DIR <- \"$BASE\"|" "$HERE/old/extract_ct_full_parcels.R" > "$GEN/extract_ct_full_parcels_sens.R"
echo "== generating full-parcel seeds"; Rscript "$GEN/extract_ct_full_parcels_sens.R" > "$GEN/log_fullparcels.txt" 2>&1 || { tail -20 "$GEN/log_fullparcels.txt"; exit 1; }
finalize () { local out="$ROOT/$1"; mkdir -p "$out/_not_in_final_set"
  for d in "$out"/*/; do s=$(basename "$d"); case "$s" in documentation|_not_in_final_set|*_$2) continue;; esac
    if grep -qx "$s" "$LIST" && ! echo " $NOT_FINAL " | grep -q " $s "; then mv "$out/$s" "$out/${s}_$2"; else mv "$out/$s" "$out/_not_in_final_set/$s"; fi; done
  for s in $NOT_FINAL; do [ -d "$out/${s}_$2" ] && mv "$out/${s}_$2" "$out/_not_in_final_set/$s"; done
  for d in "$out"/*_$2/; do s=$(basename "$d"); cp "$TEMPLATE" "$d/scinet_SCAsubmit.sh"; sed -i '' "s/STUDYNAME/$s/g" "$d/scinet_SCAsubmit.sh"; done
  echo "   $1: $(ls -d "$out"/*_$2 | wc -l) studies ready (expect 25); set aside $(ls "$out/_not_in_final_set" | wc -l)"
  f="$out/Abe_2016_BD1_$2/all_peaks.nii.gz"; [ -f "$f" ] && echo "   Abe_2016_BD1_$2 seed voxels: $(fslstats "$f" -V | awk '{print $1}')   (primary 8-mm = 9185)"; }
finalize centroid_4mm_spheres 4mm
finalize full_parcels parcel
echo; echo "== next (Mac):"
echo "rsync -avzP \"$ROOT/\" trillium:/scratch/USERNAME/bipolar_network_meta_analysis/02_peak_outputs/ct_studies/sensitivity_analysis/"
echo "rsync -avzP \"$BASE/01_scripts/\" trillium:/scratch/USERNAME/bipolar_network_meta_analysis/01_scripts/"
