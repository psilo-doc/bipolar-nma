#!/usr/bin/env python3
"""A4: study lists, seed-set tables and seed volumes for dataset v2; checks every v2 seed against the v1 SCA_ROIS seed.
Usage: python3 make_v2_lists.py <ROOT>
"""
import sys, re
from pathlib import Path
import numpy as np, pandas as pd, nibabel as nib
ROOT = Path(sys.argv[1]).resolve(); V2 = ROOT / "02_peak_outputs_v2"; SCA = ROOT / "00_raw_data/SCA_ROIS"; SENS = ROOT / "00_raw_data/SCA_ROIS_sensitivity"
OUT = ROOT / "00_raw_data/literature/revision_inputs_v2"; OUT.mkdir(exist_ok=True)
PKG = ROOT / "04_manuscript/NatureMH/Revision_One/revision_1/code_package_2026-11-11/pipeline"
EXCL = ["Foland_Ross_2011", "de_Azevedo_Marques_Perico_2011", "Oertel-Knochel_2014", "Nugent_2006_Medicated", "Nugent_2006_Nonmedicated", "Ohi_2022"]
CT_THAL = {"Li_2023", "rimol_2010"}  # region studies whose _thal set is the 8-mm centroid seed (thalamus centroid from Harvard-Oxford)
def load(p): return (nib.load(str(p)).get_fdata() > 0)

s125 = [l.strip() for l in open(PKG / "step8_relocated_seeds/studies_125.txt") if l.strip()]
assert len(s125) == 125 and all(e in s125 for e in EXCL)
sets = [s for s in s125 if s not in EXCL]; assert len(sets) == 119
clin = pd.read_excel(ROOT / "00_raw_data/literature/clinical_data/clinical_data_rough_compiled.xlsx")
nos = pd.read_csv(ROOT / "04_manuscript/NatureMH/supplement/eTable_6_NOS.csv")
assert set(nos.study_id) == set(sets), f"NOS ids != study list: {set(nos.study_id) ^ set(sets)}"
def norm(x): x = re.sub(r"_thal$", "", str(x).strip().lower()); x = re.sub(r"[\s\-]+", "_", x); return re.sub(r"_+", "_", x)   # as merge_zstats_with_clinical_with_thal.py
assert {norm(x) for x in clin.study_id} == {norm(s) for s in sets}, f"clinical ids != study list: {({norm(x) for x in clin.study_id} ^ {norm(s) for s in sets})}"

def job_for(s):
    if s in ("Wilke_2004", "James_2011", "Matsuo_2012"): return s
    if s.endswith("_thal") and s[:-5] in CT_THAL: return s[:-5]
    return s
co = pd.read_csv(ROOT / "00_raw_data/literature/coordinate_studies/coordinates.csv"); th = pd.read_excel(ROOT / "00_raw_data/literature/thalamus_studies/thalamus_coordinates.xlsx")
ct = pd.read_csv(ROOT / "00_raw_data/literature/ct_studies/data.csv", encoding="utf-8-sig")
rows, real, ident = [], [], []
for s in sets:
    j = job_for(s); p = V2 / j / "all_peaks.nii.gz"; assert p.exists(), f"no v2 seed for set {s} (job {j})"
    m = load(p); v1p = SCA / s / "all_peaks.nii.gz"; same = v1p.exists() and np.array_equal(load(v1p), m)
    if s.endswith("_thal") and s[:-5] not in CT_THAL: kind, npk = "coord", int((th.study_id == s[:-5]).sum())
    elif s in ("Wilke_2004", "James_2011", "Matsuo_2012"): kind, npk = "noncoord", 0
    elif (co.study_id == s).any(): kind, npk = "coord", int((co.study_id == s).sum())
    else: kind, npk = "CT", 0; assert (ct.study_name == re.sub('_thal$', '', s)).any(), f"{s}: not a coordinate, region or mask study"
    rows.append(dict(study_id=s, kind=kind, seed_vox=float(m.sum()), n_peaks=float(npk), level=np.nan, mask=str(p.relative_to(ROOT)), identical_to_v1_SCA=bool(same)))
    real.append((s, str(p))); ident.append(same)
sv = pd.DataFrame(rows); sv.to_csv(OUT / "seed_volume_by_study.csv", index=False)
sv.drop(columns="identical_to_v1_SCA").to_csv(OUT / "seed_volume_by_study_for_pipeline.csv", index=False)
open(OUT / "study_list_v2.txt", "w").write("\n".join(sets) + "\n")
pd.DataFrame(real, columns=["set", "all_peaks"]).to_csv(OUT / "sets_real_v2.tsv", sep="\t", index=False, header=False)
# alt (CT seed-extent) sets: every region study except the excluded ones, 4-mm and full-parcel variants
alt = []
for s in sorted(set(ct.study_name)):
    if s in EXCL or s == "Zak_2019": continue
    for v in ("_4mm", "_parcel"):
        p = V2 / f"{s}{v}" / "all_peaks.nii.gz"; assert p.exists()
        v1p = ROOT / "02_peak_outputs/ct_studies/sensitivity_analysis" / ("centroid_4mm_spheres" if v == "_4mm" else "full_parcels") / f"{s}{v}" / "all_peaks.nii.gz"   # SCA_ROIS_sensitivity holds read-outs only
        assert (SENS / f"{s}{v}").exists(), f"{s}{v}: no v1 sensitivity read-out folder"
        alt.append((f"{s}{v}", str(p), v1p.exists() and np.array_equal(load(v1p), load(p))))
pd.DataFrame(alt, columns=["set", "all_peaks", "identical_to_v1"]).to_csv(OUT / "sets_alt_v2_check.tsv", sep="\t", index=False)
pd.DataFrame([a[:2] for a in alt]).to_csv(OUT / "sets_alt_v2.tsv", sep="\t", index=False, header=False)
chg = pd.read_csv(V2 / "v2_seed_changes.csv").set_index("set")
exp_changed = {s for s in sets if job_for(s) in chg.index and chg.loc[job_for(s), "status"] == "changed"} | {"Wilke_2004"}
got_changed = {s for s, same in zip(sets, ident) if not same}
print(f"real sets: {len(sets)}; identical to v1 SCA seed: {sum(ident)}; changed: {len(got_changed)}")
print("changed real sets:", sorted(got_changed)); print("mismatch vs builder's change list:", exp_changed ^ got_changed)
print(f"alt sets: {len(alt)}; identical to v1 sensitivity seed: {sum(a[2] for a in alt)}; changed: {sorted(a[0] for a in alt if not a[2])}")
print("v1 real sets in SCA_ROIS but not in v2 list (expected: the 6 excluded + _qc/replaced originals):", sorted(set(p.name for p in SCA.iterdir() if (p / 'all_peaks.nii.gz').exists()) - set(sets))[:40])
