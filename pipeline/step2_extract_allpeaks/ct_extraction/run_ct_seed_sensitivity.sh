#!/bin/bash
# ============================================================================
# CT seed-extent sensitivity (R1 M2): regenerate cortical-thickness seeds three ways, into a separate folder.
#   8 mm  -> centroid_8mm_check/    : confirmation only — compared voxel-for-voxel with the primary (02_peak_outputs/ct_studies/centroid_8mm_spheres)
#   4 mm  -> centroid_4mm_spheres/  : final CT studies as <study>_4mm   + SLURM submit scripts
#   full  -> full_parcels/          : final CT studies as <study>_parcel + SLURM submit scripts
# Uses the SAME fixed R script as the primary (radius only changed) and the original full-parcel script.
# Run on the Mac:   bash run_ct_seed_sensitivity.sh <path to ct_studies_8mm.txt>
# ============================================================================
set -e
BASE="${PROJECT_ROOT}"
HERE="$BASE/01_scripts/step2_extract_allpeaks/ct_extraction"
PRIMARY="$BASE/02_peak_outputs/ct_studies/centroid_8mm_spheres"
ROOT="$BASE/02_peak_outputs/ct_studies/sensitivity_analysis"
TEMPLATE="$BASE/01_scripts/step3_dual_regression/submit_script.sh"
LIST="${1:?give the path to ct_studies_8mm.txt (final CT study list)}"
[ -e "$ROOT" ] && { echo "ABORT: $ROOT exists — rename it first"; exit 1; }
command -v Rscript >/dev/null || { echo "ABORT: Rscript not found"; exit 1; }
command -v fslstats >/dev/null || { echo "ABORT: FSL not on PATH"; exit 1; }
mkdir -p "$ROOT/_generated_scripts"
GEN="$ROOT/_generated_scripts"

make_variant () {   # $1 = radius (8|4) ; $2 = output subfolder
  sed -e "s|^SPHERE_SIZE <- 8  # mm|SPHERE_SIZE <- $1  # mm  (sensitivity run; primary = 8 mm)|" \
      -e "s|^OUTPUT_DIR <- .*|OUTPUT_DIR <- \"$ROOT/$2\"|" \
      "$HERE/extract_ct_centroids_8mm_fixed.R" > "$GEN/extract_ct_centroids_${1}mm_sens.R"
  grep -q "SPHERE_SIZE <- $1" "$GEN/extract_ct_centroids_${1}mm_sens.R" || { echo "ABORT: sed failed for $1 mm"; exit 1; }
  echo "== generating ${1}-mm seeds -> $ROOT/$2"; Rscript "$GEN/extract_ct_centroids_${1}mm_sens.R" > "$GEN/log_${1}mm.txt" 2>&1 || { tail -20 "$GEN/log_${1}mm.txt"; exit 1; }
}

# ---------- 1. 8 mm confirmation ----------
make_variant 8 centroid_8mm_check
echo "== comparing regenerated 8-mm seeds with the primary (max |difference| per study; must be 0)"
bad=0; printf "%-32s %8s %8s %s\n" study vox_prim vox_new maxabsdiff > "$ROOT/centroid_8mm_check/COMPARISON_with_primary.txt"
for s in $(cat "$LIST"); do
  a="$PRIMARY/$s/all_peaks.nii.gz"; b="$ROOT/centroid_8mm_check/$s/all_peaks.nii.gz"; va=""; vb=""
  if [ -f "$a" ] && [ -f "$b" ]; then
    va=$(fslstats "$a" -V | awk '{print $1}'); vb=$(fslstats "$b" -V | awk '{print $1}')
    d=$(fslmaths "$a" -sub "$b" -abs "$ROOT/_generated_scripts/tmp_diff" -odt float && fslstats "$ROOT/_generated_scripts/tmp_diff" -R | awk '{print $2}')
    printf "%-32s %8s %8s %s\n" "$s" "$va" "$vb" "$d" >> "$ROOT/centroid_8mm_check/COMPARISON_with_primary.txt"
    awk -v d="$d" 'BEGIN{exit !(d>0)}' && bad=1
  else printf "%-32s %8s %8s %s\n" "$s" "${va:-missing}" "${vb:-missing}" "MISSING" >> "$ROOT/centroid_8mm_check/COMPARISON_with_primary.txt"; bad=1; fi
done
rm -f "$ROOT/_generated_scripts/tmp_diff.nii.gz"
cat "$ROOT/centroid_8mm_check/COMPARISON_with_primary.txt"
[ $bad -eq 0 ] && echo "   OK: regenerated 8-mm seeds identical to the primary for every final CT study" || echo "   STOP: differences found — do not proceed until understood"

# ---------- 2. 4 mm ----------
make_variant 4 centroid_4mm_spheres

# ---------- 3. full parcels ----------
sed -e "s|^OUTPUT_DIR <- .*|OUTPUT_DIR <- \"$ROOT/full_parcels\"|" -e "s|^BASE_DIR <- .*|BASE_DIR <- \"$BASE\"|" "$HERE/old/extract_ct_full_parcels.R" > "$GEN/extract_ct_full_parcels_sens.R"
echo "== generating full-parcel seeds -> $ROOT/full_parcels"; Rscript "$GEN/extract_ct_full_parcels_sens.R" > "$GEN/log_fullparcels.txt" 2>&1 || { tail -20 "$GEN/log_fullparcels.txt"; exit 1; }

# ---------- 4. keep final CT studies, suffix, submit scripts ----------
finalize () {   # $1 = subfolder ; $2 = suffix
  local out="$ROOT/$1"; mkdir -p "$out/_not_in_final_set"
  for d in "$out"/*/; do s=$(basename "$d"); case "$s" in documentation|_not_in_final_set) continue;; esac
    if grep -qx "$s" "$LIST"; then mv "$out/$s" "$out/${s}_$2"; else mv "$out/$s" "$out/_not_in_final_set/$s"; fi; done
  for d in "$out"/*_$2/; do s=$(basename "$d"); cp "$TEMPLATE" "$d/scinet_SCAsubmit.sh"; sed -i '' "s/STUDYNAME/$s/g" "$d/scinet_SCAsubmit.sh"; done
  local miss=""; for s in $(cat "$LIST"); do [ -d "$out/${s}_$2" ] || miss="$miss $s"; done
  echo "   $1: $(ls -d "$out"/*_$2 2>/dev/null | wc -l) studies ready; set aside $(ls "$out/_not_in_final_set" | wc -l); missing:${miss:- none}"
  f="$out/Abe_2016_BD1_$2/all_peaks.nii.gz"; [ -f "$f" ] && echo "   Abe_2016_BD1_$2 seed voxels: $(fslstats "$f" -V | awk '{print $1}')   (primary 8-mm = 9185)"
}
finalize centroid_4mm_spheres 4mm
finalize full_parcels parcel

echo
echo "== next (Mac): sync to Trillium"
echo "rsync -avzP \"$ROOT/\" trillium:/scratch/USERNAME/bipolar_network_meta_analysis/02_peak_outputs/ct_studies/sensitivity_analysis/"
echo "rsync -avzP \"$BASE/01_scripts/\" trillium:/scratch/USERNAME/bipolar_network_meta_analysis/01_scripts/"
echo "== then (Trillium):"
echo "bash /scratch/USERNAME/bipolar_network_meta_analysis/01_scripts/step3_dual_regression/launch_seed_sensitivity.sh centroid_4mm_spheres 4mm --dry-run"
echo "bash /scratch/USERNAME/bipolar_network_meta_analysis/01_scripts/step3_dual_regression/launch_seed_sensitivity.sh full_parcels parcel --dry-run"
