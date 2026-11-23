#!/usr/bin/env python3
"""C1: build the ALE input for dataset v2 from coordinates_with_thal.csv and the clinical workbook, then merge the CBNM subgroup
columns exactly as ale/run/merging_data.py does (its functions are imported; its hard-coded Spark paths are not used).
  coordinates_for_nimare.csv           : study_id, contrast=BD_vs_HC, x, y, z, sample_size (= clinical n_patients), space=MNI
  coordinates_for_nimare_with_subgroups: + _study_base, the 8 clinical columns, the 6 derived group labels
Mode verify: rebuild from the FROZEN v1 inputs and compare with the v1 ALE input in the code package (must be identical).
Mode build : build from the LIVE v2 inputs into <outdir>, print counts, Hozer bins and md5.
Usage: python3 make_nimare_coords_v2.py verify|build <ROOT> [outdir]
"""
import sys, re, hashlib, importlib.util
from pathlib import Path
import pandas as pd, numpy as np
mode, ROOT = sys.argv[1], Path(sys.argv[2]).resolve()
PKG = ROOT / "04_manuscript/NatureMH/Revision_One/revision_1/code_package_2026-11-11"
spec = importlib.util.spec_from_file_location("merging_data", PKG / "ale/run/merging_data.py"); md = importlib.util.module_from_spec(spec); spec.loader.exec_module(md)
def norm(x): x = str(x).strip().lower(); x = re.sub(r"[\s\-]+", "_", x); return re.sub(r"_+", "_", x)
def build(coord_csv, clin_xlsx):
    co = pd.read_csv(coord_csv); cl = pd.read_excel(clin_xlsx)
    n = dict(zip(cl.study_id.map(norm), pd.to_numeric(cl.n_patients, errors="coerce")))
    out = pd.DataFrame({"study_id": co.study_id, "contrast": "BD_vs_HC", "x": co.MNIX, "y": co.MNIY, "z": co.MNIZ,
                        "sample_size": co.study_id.map(lambda s: n.get(norm(s))), "space": "MNI"})
    assert out.sample_size.notna().all(), f"no clinical n for {sorted(set(out.study_id[out.sample_size.isna()]))}"
    out["sample_size"] = out.sample_size.astype(int)
    # ---- merging_data.py, step for step
    # NOTE: the packaged merging_data.py collapses ids to author_year (base_author_year), which gives split-sample rows
    # (Altamura_2018_P/NP, Maller_2014_BD1/allBD, Ha_2009_BD1/BD2, Xiao_2020_*) the first row's clinical values and does NOT
    # reproduce the v1 input. The v1 input's _study_base is the lower-cased study_id, i.e. an exact-id merge; that is used here.
    meta = cl.copy(); meta["_mk"] = meta[md.KEY].astype(str).map(md.normalize_id)       # merge key: lower-case, hyphens/spaces -> underscore
    meta_sub = meta[["_mk"] + md.RAW_COLS].copy(); assert not meta_sub._mk.duplicated().any(), "duplicate clinical ids after normalisation"
    coords = out.copy(); coords[md.BASE_KEY] = coords[md.KEY].str.strip().str.lower(); coords["_mk"] = coords[md.KEY].map(md.normalize_id)
    merged = md.add_derived_groups(coords.merge(meta_sub, on="_mk", how="left").drop(columns="_mk"))
    return out, merged
if mode == "verify":
    fz = ROOT / "00_raw_data/literature/_v1_inputs_frozen_2026-11-17"
    out, merged = build(fz / "coordinates_with_thal.csv", fz / "clinical_data_rough_compiled.xlsx")
    ref = pd.read_csv(PKG / "data/ale_input_coordinates_for_nimare_with_subgroups.csv")
    assert list(ref.columns) == list(merged.columns), (list(ref.columns), list(merged.columns))
    same = True
    for c in ref.columns:
        a, b = ref[c], merged[c]
        eq = (a.fillna("<NA>").astype(str) == b.fillna("<NA>").astype(str)) if a.dtype == object or b.dtype == object else np.isclose(a.astype(float), b.astype(float), equal_nan=True)
        if not eq.all(): same = False; print(f"column {c}: {int((~eq).sum())} rows differ; e.g. {ref.loc[~eq, ['study_id', c]].head(3).values.tolist()} vs {merged.loc[~eq, c].head(3).tolist()}")
    print("v1 ALE input reproduced from frozen inputs:", same, f"({len(merged)} rows, {merged.study_id.nunique()} studies)")
else:
    outdir = Path(sys.argv[3]); outdir.mkdir(parents=True, exist_ok=True); lit = ROOT / "00_raw_data/literature"
    out, merged = build(lit / "coordinate_studies/coordinates_with_thal.csv", lit / "clinical_data/clinical_data_rough_compiled.xlsx")
    out.to_csv(outdir / "coordinates_for_nimare_v2.csv", index=False); p = outdir / "coordinates_for_nimare_with_subgroups_v2.csv"; merged.to_csv(p, index=False)
    print(f"rows {len(merged)}, studies {merged.study_id.nunique()}, main_analysis==1: {int((merged.main_analysis == 1).sum())} foci / {merged[merged.main_analysis == 1].study_id.nunique()} studies")
    h = merged[merged.study_id.str.startswith("Hozer")]; print("Hozer_2021 age", h.age_patients.iloc[0], h._Age40Group.iloc[0], h._Age3Group.iloc[0])
    print("unmatched clinical rows:", sorted(set(merged.study_id[merged.main_analysis.isna()])))
    for c in ["_Age40Group", "_Age3Group", "_BDTypeGroup123", "_BDTypeGroupOther", "_MoodStateGroup", "_PredMoodGroup"]:
        print(c, merged.drop_duplicates("study_id")[c].value_counts(dropna=False).to_dict())
    print("md5", hashlib.md5(p.read_bytes()).hexdigest(), p)
