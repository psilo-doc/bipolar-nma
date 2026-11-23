#!/bin/bash
# Verify the three CT seed sets. For every final study:
#   vox8   = primary 8-mm seed voxels            (must equal the regenerated 8-mm check: diff 0)
#   vox4   = 4-mm seed voxels                     (expect ~0.10–0.16 × vox8; one 4-mm sphere ≈ 33 vox, one 8-mm ≈ 257 at 2 mm)
#   voxP   = full-parcel voxels                   (expect several × vox8)
#   4in8   = fraction of 4-mm voxels inside the 8-mm seed      (must be 1.00 — same centroids, smaller radius)
#   8inP   = fraction of 8-mm voxels inside the full parcel    (high but <1 is normal: spheres spill over parcel borders)
#   nreg   = number of DK regions from centroids.csv (8-mm / 4-mm / parcel must agree)
#   submit = scinet_SCAsubmit.sh present with STUDYNAME replaced
# Run on the Mac: bash check_ct_seed_sensitivity.sh
BASE="${PROJECT_ROOT}"
P="$BASE/02_peak_outputs/ct_studies/centroid_8mm_spheres"; R="$BASE/02_peak_outputs/ct_studies/sensitivity_analysis"
T=$(mktemp -d); fail=0
vox () { fslstats "$1" -V 2>/dev/null | awk '{print $1}'; }
printf "%-30s %6s %6s %7s %5s %5s %8s %6s  %s\n" study vox8 vox4 voxP 4in8 8inP nreg submit status
for d in "$R"/centroid_4mm_spheres/*_4mm/; do
  s=$(basename "$d" _4mm); st=""
  a8="$P/$s/all_peaks.nii.gz"; c8="$R/centroid_8mm_check/$s/all_peaks.nii.gz"; a4="$d/all_peaks.nii.gz"; aP="$R/full_parcels/${s}_parcel/all_peaks.nii.gz"
  for f in "$a8" "$c8" "$a4" "$aP"; do [ -f "$f" ] || st="$st missing:$(basename $(dirname $f))"; done
  if [ -z "$st" ]; then
    v8=$(vox "$a8"); v4=$(vox "$a4"); vP=$(vox "$aP")
    fslmaths "$a8" -sub "$c8" -abs "$T/d" -odt float; dmax=$(fslstats "$T/d" -R | awk '{print $2}'); awk -v x="$dmax" 'BEGIN{exit !(x>0)}' && st="$st 8mm-check-DIFFERS"
    fslmaths "$a4" -mas "$a8" "$T/m4"; in48=$(awk -v a="$(vox $T/m4)" -v b="$v4" 'BEGIN{printf "%.2f", (b>0)?a/b:0}')
    fslmaths "$a8" -mas "$aP" "$T/m8"; in8P=$(awk -v a="$(vox $T/m8)" -v b="$v8" 'BEGIN{printf "%.2f", (b>0)?a/b:0}')
    ratio=$(awk -v a="$v4" -v b="$v8" 'BEGIN{printf "%.3f", a/b}')
    awk -v r="$ratio" 'BEGIN{exit !(r<0.08 || r>0.22)}' && st="$st 4/8-ratio=$ratio"
    [ "$in48" = "1.00" ] || st="$st 4mm-not-inside-8mm"
    awk -v a="$vP" -v b="$v8" 'BEGIN{exit !(a<=b)}' && st="$st parcel-not-larger"
    n8=$(tail -n +2 "$P/$s/centroids.csv" 2>/dev/null | cut -d, -f2 | sort -u | wc -l | tr -d ' '); n4=$(tail -n +2 "$d/centroids.csv" 2>/dev/null | cut -d, -f2 | sort -u | wc -l | tr -d ' ')
    nP=$(ls "$R/full_parcels/${s}_parcel"/*.nii.gz 2>/dev/null | grep -v -E "all_peaks|aparcinMNI152" | wc -l | tr -d ' ')
    nreg="$n8/$n4/$nP"; { [ "$n8" = "$n4" ] && [ "$n8" = "$nP" ]; } || st="$st nreg-mismatch"
    um=$(grep -v -i ventricle "$R/full_parcels/${s}_parcel/unmatched_regions.txt" 2>/dev/null | tr '\n' ','); [ -n "$um" ] && st="$st parcel-unmatched:$um"   # ventricles are not GM: excluded in all methods
    sub="ok"; for f in "$d/scinet_SCAsubmit.sh" "$R/full_parcels/${s}_parcel/scinet_SCAsubmit.sh"; do { [ -f "$f" ] && ! grep -q STUDYNAME "$f" && grep -q "_4mm\|_parcel" "$f"; } || sub="BAD"; done
    [ "$sub" = "ok" ] || st="$st submit-script"
  else v8=-; v4=-; vP=-; in48=-; in8P=-; nreg=-; sub=-; fi
  [ -z "$st" ] && st="OK" || fail=1
  printf "%-30s %6s %6s %7s %5s %5s %8s %6s  %s\n" "$s" "$v8" "$v4" "$vP" "$in48" "$in8P" "$nreg" "$sub" "$st"
done
echo; echo "4mm studies: $(ls -d "$R"/centroid_4mm_spheres/*_4mm | wc -l | tr -d ' ')   parcel studies: $(ls -d "$R"/full_parcels/*_parcel | wc -l | tr -d ' ')   (expect 26 each)"
echo "set aside — 4mm: $(ls "$R/centroid_4mm_spheres/_not_in_final_set" | tr '\n' ' ')"; echo "set aside — parcel: $(ls "$R/full_parcels/_not_in_final_set" | tr '\n' ' ')"
rm -rf "$T"; [ $fail -eq 0 ] && echo "ALL CHECKS PASSED" || echo "CHECK FAILURES above — do not sync until understood"
