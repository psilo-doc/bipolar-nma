#!/usr/bin/env python3
"""Seed masks for dataset v2 without FSL (numpy/nibabel), reproducing the v1 FSL pipeline exactly:
  coordinate studies : std2imgcoord -vox (affine inverse, rounded) -> fslmaths -kernel sphere 4 -dilD -> union -> -bin   (33 voxels/peak)
  region (DK) studies: label -> DK-centroid lookup (documentation/dk_atlas_centroids.csv, from the v1 R script) -> sphere 8 mm (257 voxels)
                       sensitivity variants: 4 mm spheres (33 voxels) and full parcels (aparcinMNI152 labels; thalamus from HO labels 4/15)
  thalamus variants  : coordinate studies from thalamus_coordinates.xlsx (same 4 mm spheres)
Modes:
  verify  <ROOT>                 rebuild every v1 seed from the FROZEN v1 inputs and compare voxel-for-voxel with 02_peak_outputs / SCA_ROIS
  build   <ROOT> <OUT_ROOT>      build every v2 seed (all studies, every variant) from the LIVE inputs into OUT_ROOT, report changes vs v1
"""
import sys, os, itertools, re
from pathlib import Path
import numpy as np, pandas as pd, nibabel as nib

ROOT = Path(sys.argv[2]).resolve()
TPL = nib.load(str(ROOT / "00_raw_data/atlases/MNI152_T1_2mm.nii.gz")); INV = np.linalg.inv(TPL.affine); SHAPE = np.array(TPL.shape)
APARC = nib.load(str(ROOT / "00_raw_data/atlases/aparcinMNI152.nii.gz")).get_fdata().astype(int)
HO = nib.load(str(ROOT / "00_raw_data/atlases/HarvardOxford-sub-maxprob-thr25-2mm.nii.gz")).get_fdata().astype(int)
LOOKUP = pd.read_csv(ROOT / "02_peak_outputs/ct_studies/centroid_8mm_spheres/documentation/dk_atlas_centroids.csv")
def kernel(r_mm): return [np.array(o) for o in itertools.product(range(-r_mm // 2, r_mm // 2 + 1), repeat=3) if sum(x * x for x in o) * 4 <= r_mm * r_mm]
K4, K8 = kernel(4), kernel(8); assert len(K4) == 33 and len(K8) == 257

def sphere_union(voxels, K):
    m = np.zeros(SHAPE, dtype=np.uint8)
    for v in voxels:
        for o in K:
            p = v + o
            if (p >= 0).all() and (p < SHAPE).all(): m[tuple(p)] = 1
    return m
def mm2vox(xyz): return np.round(INV @ np.array([*xyz, 1.0]))[:3].astype(int)
def coord_mask(coords): return sphere_union([mm2vox(c) for c in coords], K4)

def norm_region(r):
    r = r.strip().lower(); r = re.sub(r"^l_", "left_", r); r = re.sub(r"^r_", "right_", r)
    for a, b in [("frontalpole", "frontal pole"), ("bankststs", "bankssts"), ("banksts", "bankssts"), ("accumbens_area", "accumbens area"), ("thalamus_proper", "thalamus")]: r = r.replace(a, b)
    return r.replace("_", " ")
_lk = LOOKUP.assign(norm=LOOKUP.region_name.str.lower().str.replace("_", " ", regex=False))
def match_label(region):
    n = norm_region(region); ex = _lk[_lk.norm == n]
    if len(ex): return int(ex.label.iloc[0])
    pa = _lk[_lk.norm.str.contains(n, regex=False)]
    return int(pa.label.iloc[0]) if len(pa) else None
def region_centroids(regions):
    rows, unmatched = [], []
    for r in [t for t in str(regions).split(",") if t.strip()]:
        lab = match_label(r)
        if lab is None: unmatched.append(r.strip()); continue
        rows.append(_lk[_lk.label == lab].iloc[0])
    return pd.DataFrame(rows), unmatched
def ct_mask(regions, variant):
    cen, un = region_centroids(regions)
    if variant in ("8mm", "4mm"):
        return sphere_union([np.array([int(r.vox_x), int(r.vox_y), int(r.vox_z)]) for _, r in cen.iterrows()], K8 if variant == "8mm" else K4), un
    m = np.zeros(SHAPE, dtype=np.uint8)
    for _, r in cen.iterrows():
        lab = int(r.label)
        if lab in (11, 12): m[HO == (4 if lab == 11 else 15)] = 1          # thalamus from Harvard-Oxford
        else: m[APARC == lab] = 1
    return m, un
def load_mask(p): return (nib.load(str(p)).get_fdata() > 0).astype(np.uint8)
def save_mask(m, p):
    p.parent.mkdir(parents=True, exist_ok=True); img = nib.Nifti1Image(m.astype(np.float32), TPL.affine, TPL.header.copy()); img.set_data_dtype(np.float32); nib.save(img, str(p))

def all_jobs(lit):
    """(name, kind, payload, v1_path) for every seed set in the design."""
    co = pd.read_csv(lit / "coordinate_studies/coordinates.csv", encoding="utf-8-sig").dropna(); co[["MNIX", "MNIY", "MNIZ"]] = co[["MNIX", "MNIY", "MNIZ"]].astype(int)
    th = pd.read_excel(lit / "thalamus_studies/thalamus_coordinates.xlsx")
    ct = pd.read_csv(lit / "ct_studies/data.csv", encoding="utf-8-sig")
    jobs = []
    for s, g in co.groupby("study_id", sort=True): jobs.append((s, "coord", g[["MNIX", "MNIY", "MNIZ"]].values, ROOT / f"02_peak_outputs/coordinate_studies/{s}/all_peaks.nii.gz"))
    for s, g in th.groupby("study_id", sort=True): jobs.append((f"{s}_thal", "coord", g[["X", "Y", "Z"]].values, ROOT / f"02_peak_outputs/thalamus_studies/coordinate_studies/{s}/all_peaks.nii.gz"))
    for _, r in ct.drop_duplicates("study_name").iterrows():
        s = r.study_name
        jobs.append((s, "8mm", r.regions, ROOT / f"02_peak_outputs/ct_studies/centroid_8mm_spheres/{s}/all_peaks.nii.gz"))
        jobs.append((f"{s}_4mm", "4mm", r.regions, ROOT / f"02_peak_outputs/ct_studies/sensitivity_analysis/centroid_4mm_spheres/{s}_4mm/all_peaks.nii.gz"))
        jobs.append((f"{s}_parcel", "parcel", r.regions, ROOT / f"02_peak_outputs/ct_studies/sensitivity_analysis/full_parcels/{s}_parcel/all_peaks.nii.gz"))
    return jobs
def build_one(kind, payload):
    if kind == "coord": return coord_mask(payload), []
    return ct_mask(payload, kind)

if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "verify":
        lit = ROOT / "00_raw_data/literature"; fz = lit / "_v1_inputs_frozen_2026-11-17"
        # frozen inputs live flat in one folder: rebuild the expected layout in memory
        class L: pass
        tmp = Path(os.environ.get("TMPDIR", "/tmp")) / "v1_frozen_layout"; (tmp / "coordinate_studies").mkdir(parents=True, exist_ok=True); (tmp / "thalamus_studies").mkdir(exist_ok=True); (tmp / "ct_studies").mkdir(exist_ok=True)
        import shutil
        shutil.copy(fz / "coordinates.csv", tmp / "coordinate_studies/coordinates.csv"); shutil.copy(fz / "thalamus_coordinates.xlsx", tmp / "thalamus_studies/thalamus_coordinates.xlsx"); shutil.copy(fz / "data.csv", tmp / "ct_studies/data.csv")
        res = {"identical": 0, "differ": [], "missing_v1": [], "unmatched": {}}
        for name, kind, payload, v1p in all_jobs(tmp):
            m, un = build_one(kind, payload)
            if un: res["unmatched"][name] = un
            if not v1p.exists(): res["missing_v1"].append(name); continue
            r = load_mask(v1p)
            if np.array_equal(r, m): res["identical"] += 1
            else: res["differ"].append((name, int(r.sum()), int(m.sum()), int((r != m).sum())))
        print(f"identical: {res['identical']}; differ: {len(res['differ'])}; no v1 file: {len(res['missing_v1'])}")
        print("differ:", res["differ"]); print("no v1 file:", res["missing_v1"]); print("unmatched labels:", res["unmatched"])
    elif mode == "build":
        out = Path(sys.argv[3]).resolve(); lit = ROOT / "00_raw_data/literature"; rows = []
        for name, kind, payload, v1p in all_jobs(lit):
            m, un = build_one(kind, payload)
            dest = out / name / "all_peaks.nii.gz"; save_mask(m, dest)
            v1 = load_mask(v1p) if v1p.exists() else None
            rows.append(dict(set=name, kind=kind, n_items=len(payload) if kind == "coord" else len([t for t in str(payload).split(",") if t.strip()]), vox_v2=int(m.sum()), vox_v1=(int(v1.sum()) if v1 is not None else None),
                             status=("new" if v1 is None else ("unchanged" if np.array_equal(v1, m) else "changed")), unmatched=";".join(un)))
        df = pd.DataFrame(rows); df.to_csv(out / "v2_seed_changes.csv", index=False)
        print(df.status.value_counts().to_dict()); print(df[df.status != "unchanged"].to_string())
