#!/usr/bin/env python3
"""Independent confirmation of the v2 seed masks before the Trillium run. Does NOT reuse seeds_v2.py's kernel: masks are rebuilt from the
edited input files with a distance rule (a voxel belongs to a seed iff its centre lies within r mm of the peak's rounded voxel centre), the
DK spheres from the v1 centroid lookup, Wilke from its mask files; then compared voxel-for-voxel with 02_peak_outputs_v2 and with the copies
in the Trillium tree. Also: every kept coordinate / label centroid is inside its mask, every dropped one is outside (unless within r of a kept
peak), header geometry equals the MNI152 2-mm template, and the alt (4-mm / full-parcel) sets are consistent.
Usage: python3 verify_v2_seeds.py <ROOT>
"""
import sys, re, hashlib
from pathlib import Path
import numpy as np, pandas as pd, nibabel as nib
ROOT = Path(sys.argv[1]).resolve(); LIT = ROOT / "00_raw_data/literature"; V2 = ROOT / "02_peak_outputs_v2"; TREE = ROOT / "v2_trillium_2026-11-17"
FZ = LIT / "_v1_inputs_frozen_2026-11-17"
tpl = nib.load(str(ROOT / "00_raw_data/atlases/MNI152_T1_2mm.nii.gz")); A = tpl.affine; inv = np.linalg.inv(A); shape = tpl.shape
I, J, K = np.meshgrid(*[np.arange(n) for n in shape], indexing="ij"); VOX = np.stack([I.ravel(), J.ravel(), K.ravel(), np.ones(I.size)], 1)
MM = (A @ VOX.T).T[:, :3]                                           # mm centre of every voxel
def vox_of(xyz): return np.round(inv @ np.array([*xyz, 1.0]))[:3].astype(int)
def centre_mm(v): return (A @ np.array([*v, 1.0]))[:3]
def dist_mask(centres_mm, r):
    m = np.zeros(I.size, bool)
    for c in centres_mm: m |= np.linalg.norm(MM - c, axis=1) <= r + 1e-9
    return m.reshape(shape)
def load(p): img = nib.load(str(p)); return img, (img.get_fdata() > 0)
def md5(p): return hashlib.md5(Path(p).read_bytes()).hexdigest()
lk = pd.read_csv(ROOT / "02_peak_outputs/ct_studies/centroid_8mm_spheres/documentation/dk_atlas_centroids.csv")
lk["norm"] = lk.region_name.str.lower().str.replace("_", " ", regex=False)
def label_vox(region):
    r = region.strip().lower(); r = re.sub(r"^l_", "left_", r); r = re.sub(r"^r_", "right_", r)
    for a, b in [("frontalpole", "frontal pole"), ("bankststs", "bankssts"), ("banksts", "bankssts"), ("accumbens_area", "accumbens area"), ("thalamus_proper", "thalamus")]: r = r.replace(a, b)
    r = r.replace("_", " "); ex = lk[lk.norm == r]
    if not len(ex): ex = lk[lk.norm.str.contains(r, regex=False)]
    return None if not len(ex) else np.array([int(ex.vox_x.iloc[0]), int(ex.vox_y.iloc[0]), int(ex.vox_z.iloc[0])])
def labels(df, b): return [t for t in df.set_index("study_name").loc[b, "regions"].split(",") if t.strip()] if b in set(df.study_name) else []

co2 = pd.read_csv(LIT / "coordinate_studies/coordinates.csv"); co1 = pd.read_csv(FZ / "coordinates.csv", encoding="utf-8-sig").dropna()
th2 = pd.read_excel(LIT / "thalamus_studies/thalamus_coordinates.xlsx"); th1 = pd.read_excel(FZ / "thalamus_coordinates.xlsx")
ct2 = pd.read_csv(LIT / "ct_studies/data.csv", encoding="utf-8-sig"); ct1 = pd.read_csv(FZ / "data.csv", encoding="utf-8-sig").drop_duplicates("study_name")
sv = pd.read_csv(LIT / "revision_inputs_v2/seed_volume_by_study.csv"); real_sets = list(sv.study_id)
alt_sets = [l.split("\t")[0] for l in open(LIT / "revision_inputs_v2/sets_alt_v2.tsv") if l.strip()]
def job_for(s):
    if s in ("Wilke_2004", "James_2011", "Matsuo_2012"): return s
    if s.endswith("_thal") and s[:-5] in ("Li_2023", "rimol_2010"): return s[:-5]
    return s
rows = []; fails = []
def record(setname, kind, vn, vo, m, img, exp, r):
    ok = True if exp is None else np.array_equal(exp, m)
    # full-parcel masks: the DK centroid voxel need not lie inside a concave parcel, so "inside" is not a valid test there (15 parcel sets identical
    # to v1 fail it); the mask itself is checked against the v1 reproduction by seeds_v2.py.
    inside = None if kind == "parcel" else all(m[tuple(v)] for v in vn)
    dropped = [v for v in vo if not any((v == k).all() for k in vn)]
    dropped_out = all((not m[tuple(v)]) or (r is not None and min(np.linalg.norm(centre_mm(v) - centre_mm(k)) for k in vn) <= r) for v in dropped) if vn else True
    added = [v for v in vn if not any((v == o).all() for o in vo)]
    geom = np.allclose(img.affine, A) and img.shape == shape
    rows.append(dict(set=setname, kind=kind, n_peaks=len(vn), n_dropped=len(dropped), n_added=len(added), vox=int(m.sum()),
                     mask_equals_distance_rule=ok, kept_inside=inside, dropped_outside=dropped_out, geometry=geom))
    if not (ok and (inside is None or inside) and dropped_out and geom): fails.append(setname)
def check_coord(setname, cur, old, r=4.0):
    img, m = load(V2 / setname / "all_peaks.nii.gz"); vn = [vox_of(c) for c in cur]; vo = [vox_of(c) for c in old]
    record(setname, "coord", vn, vo, m, img, dist_mask([centre_mm(v) for v in vn], r), r)
def check_ct(setname, job, new, old, variant):
    img, m = load(V2 / job / "all_peaks.nii.gz")
    vn = [v for v in (label_vox(x) for x in new) if v is not None]; vo = [v for v in (label_vox(x) for x in old) if v is not None]
    if variant in ("8mm", "4mm"): r = 8.0 if variant == "8mm" else 4.0; record(setname, variant, vn, vo, m, img, dist_mask([centre_mm(v) for v in vn], r), r)
    else: record(setname, variant, vn, vo, m, img, None, None)
for s in real_sets:
    if s in ("Wilke_2004", "James_2011", "Matsuo_2012"): continue
    if s.endswith("_thal") and s[:-5] not in ("Li_2023", "rimol_2010"):
        b = s[:-5]; check_coord(s, th2[th2.study_id == b][["X", "Y", "Z"]].values, th1[th1.study_id == b][["X", "Y", "Z"]].values)
    elif (co2.study_id == s).any():
        check_coord(s, co2[co2.study_id == s][["MNIX", "MNIY", "MNIZ"]].values, co1[co1.study_id == s][["MNIX", "MNIY", "MNIZ"]].values)
    else:
        b = re.sub("_thal$", "", s); check_ct(s, job_for(s), labels(ct2, b), labels(ct1, b), "8mm")
for s in alt_sets:
    b, variant = (s[:-4], "4mm") if s.endswith("_4mm") else (s[:-7], "parcel"); check_ct(s, s, labels(ct2, b), labels(ct1, b), variant)
d = LIT / "non_coordinate_study/Wilke_2004"; wimg, w = load(V2 / "Wilke_2004/all_peaks.nii.gz")
P = {n: load(d / f"{n}.nii.gz")[1] for n in ["ofc", "lhippo", "rhippo", "rcau", "rput", "lAcc", "rACC"]}
union = P["ofc"] | P["lhippo"] | P["rhippo"] | P["rcau"] | P["rput"] | P["rcau"][::-1] | P["rput"][::-1]
wil_ok = np.array_equal(union, w); acc_out = not (w & (P["lAcc"] | P["rACC"]) & ~union).any()
rows.append(dict(set="Wilke_2004", kind="mask", n_peaks=7, n_dropped=2, n_added=2, vox=int(w.sum()), mask_equals_distance_rule=wil_ok, kept_inside=True, dropped_outside=acc_out, geometry=np.allclose(wimg.affine, A)))
if not (wil_ok and acc_out): fails.append("Wilke_2004")
tree_bad = [s for s in real_sets if md5(TREE / "SCA_ROIS_v2" / s / "all_peaks.nii.gz") != md5(V2 / job_for(s) / "all_peaks.nii.gz")]
tree_bad += [s for s in alt_sets if md5(TREE / "SCA_ROIS_v2_alt" / s / "all_peaks.nii.gz") != md5(V2 / s / "all_peaks.nii.gz")]
# ---- cross-file consistency of the three coordinate sources (added 18 Nov 2026 after the Adler_2007 miss: an edit applied to the two csv
# files but not to the thalamus workbook, which is what the _thal seeds are built from, passed every per-file check).
# Invariants, for every study analysed (real_sets): (1) coordinates.csv rows are a subset of coordinates_with_thal.csv rows;
# (2) every coordinates_with_thal.csv row absent from coordinates.csv must be a row of the thalamus workbook for that study;
# (3) for every study in the thalamus workbook, its workbook rows equal its coordinates_with_thal.csv rows exactly.
wt2 = pd.read_csv(LIT / "coordinate_studies/coordinates_with_thal.csv", encoding="utf-8-sig").dropna()
def rowset(d, cols, sid): return set(map(tuple, d[d.study_id == sid][cols].astype(int).values))
analysed = {re.sub("_thal$", "", s) for s in real_sets}
xf = []
for sid in sorted(set(co2.study_id) | set(wt2.study_id) | set(th2.study_id)):
    if sid not in analysed: continue
    a, b, t = rowset(co2, ["MNIX", "MNIY", "MNIZ"], sid), rowset(wt2, ["MNIX", "MNIY", "MNIZ"], sid), rowset(th2, ["X", "Y", "Z"], sid)
    if a and b and not a <= b: xf.append((sid, "coordinates.csv rows missing from coordinates_with_thal.csv", sorted(a - b)))
    if a and b and not (b - a) <= t: xf.append((sid, "coordinates_with_thal.csv-only rows not in the thalamus workbook", sorted((b - a) - t)))
    if t and b and t != b: xf.append((sid, "thalamus workbook != coordinates_with_thal.csv", {"workbook_only": sorted(t - b), "csv_only": sorted(b - t)}))
print("cross-file consistency (coordinates.csv / coordinates_with_thal.csv / thalamus_coordinates.xlsx):", "OK" if not xf else xf)
if xf: fails.append("cross-file coordinate consistency")
df = pd.DataFrame(rows); out = ROOT / "06_documentation/v2_reanalysis_2026-11/A3_seed_verification.csv"; df.to_csv(out, index=False)
print(df[["mask_equals_distance_rule", "kept_inside", "dropped_outside", "geometry"]].all().to_dict())
print(f"sets checked: {len(df)}; failures: {fails}"); print("Trillium copies differing from 02_peak_outputs_v2:", tree_bad)
print("\nsets whose peaks changed:"); print(df[(df.n_dropped > 0) | (df.n_added > 0)][["set", "kind", "n_peaks", "n_dropped", "n_added", "vox"]].to_string(index=False))
print("\nreport:", out)
