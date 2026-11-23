#!/usr/bin/env python3
"""
Correct the 12 subcortical columns of the merged CSVs (step 7, 02_merge output).

Why: step 6 extracted subcortical means with `subcort-atlas.nii.gz`, whose labels 1-10 are
accumbens, amygdala, caudate, hippocampus, putamen (L then R) with no thalamus or pallidum, and
labels 14/16 are stray voxels; `extract_parcel_zstats*.py` named those 12 values as
Thal/Caud/Put/Pall/Hipp/Amyg L then R. This script recomputes the 12 columns as the mean Z
within the Harvard-Oxford subcortical atlas (maxprob thr25, 2 mm) labels:
  L: Thalamus 4, Caudate 5, Putamen 6, Pallidum 7, Hippocampus 9, Amygdala 10
  R: Thalamus 15, Caudate 16, Putamen 17, Pallidum 18, Hippocampus 19, Amygdala 20
from each study's group Z-map (zstats[_pos|_neg|_signed].nii.gz in 00_raw_data/SCA_ROIS/<study>/).
Mean-within-label is exactly what `mri_segstats --avgwf` computes (checked to 5e-6 on the old atlas).
All other columns are left untouched. Writes <input>_rev2.csv unless --inplace.

Usage (from the package root):
  python3 01_scripts/step7_meta_analysis/01_extract_zstats/fix_subcortical_columns_HO.py \
      --atlas <HarvardOxford-sub-maxprob-thr25-2mm.nii.gz> --sca 00_raw_data/SCA_ROIS \
      --merged 03_final_results/merged_zstats_clinical_with_thal.csv [--suffix _pos] [--inplace]
"""
import argparse, os, sys
import numpy as np, pandas as pd, nibabel as nib

LAB = {"L_Thalamus": 4, "L_Caudate": 5, "L_Putamen": 6, "L_Pallidum": 7, "L_Hippocampus": 9, "L_Amygdala": 10,
       "R_Thalamus": 15, "R_Caudate": 16, "R_Putamen": 17, "R_Pallidum": 18, "R_Hippocampus": 19, "R_Amygdala": 20}

def main(a):
    atlas = nib.load(a.atlas); A = atlas.get_fdata()
    masks = {k: (A == v) for k, v in LAB.items()}
    for k, m in masks.items():
        assert m.sum() > 50, f"atlas label for {k} is empty — wrong atlas file?"
    m = pd.read_csv(a.merged); out = m.copy(); missing = []
    for i, s in enumerate(m[a.id_col].astype(str)):
        f = os.path.join(a.sca, s, f"zstats{a.suffix}.nii.gz")
        if not os.path.exists(f):
            missing.append(s); continue
        img = nib.load(f)
        assert img.shape == A.shape and np.allclose(img.affine, atlas.affine), f"{s}: Z-map grid differs from atlas"
        Z = img.get_fdata()
        for k, mk in masks.items():
            out.loc[i, k] = float(Z[mk].mean())
    if missing:
        sys.exit(f"[ERROR] no Z-map for: {missing}")
    dst = a.merged if a.inplace else a.merged.replace(".csv", "_rev2.csv")
    out.to_csv(dst, index=False)
    changed = [c for c in m.columns if not np.allclose(pd.to_numeric(m[c], errors="coerce").fillna(-9e9),
                                                       pd.to_numeric(out[c], errors="coerce").fillna(-9e9))]
    print(f"[OK] {dst}: {len(out)} studies; columns changed: {changed}")

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--atlas", required=True); p.add_argument("--sca", required=True); p.add_argument("--merged", required=True)
    p.add_argument("--suffix", default="", help="'' | _pos | _neg | _signed (must match the merged file's variant)")
    p.add_argument("--id-col", default="study_id"); p.add_argument("--inplace", action="store_true")
    main(p.parse_args())
