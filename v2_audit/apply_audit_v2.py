#!/usr/bin/env python3
"""Apply the extraction-audit corrections (audit_corrections_2026-11-17.md) to the live v1 input files, producing dataset v2.

Every change is driven by the three edit tables next to this script (v2_edits_coordinates.csv, v2_edits_labels.csv,
v2_edits_clinical.csv) and the NOS proposal (quality_control_folder/nos_proposed_final_2026-11-17.csv). Each cell touched
is printed and appended to <log_dir>/v2_edit_log.csv. The v1 files were frozen beforehand (A1); this script refuses to run
if the frozen copies are missing or if a file no longer matches its frozen md5 (i.e. it has already been edited).

Usage: python3 apply_audit_v2.py <ROOT> [--dry-run]
"""
import sys, hashlib, csv, re
from pathlib import Path
import pandas as pd
import openpyxl

ROOT = Path(sys.argv[1]).resolve(); DRY = "--dry-run" in sys.argv
HERE = Path(__file__).resolve().parent
LIT = ROOT / "00_raw_data" / "literature"
FROZEN = LIT / "_v1_inputs_frozen_2026-11-17"
LOGDIR = ROOT / "06_documentation" / "v2_reanalysis_2026-11"; LOGDIR.mkdir(parents=True, exist_ok=True)
F_WT = LIT / "coordinate_studies" / "coordinates_with_thal.csv"
F_CO = LIT / "coordinate_studies" / "coordinates.csv"
F_TH = LIT / "thalamus_studies" / "thalamus_coordinates.xlsx"
F_CT = LIT / "ct_studies" / "data.csv"
F_CL = LIT / "clinical_data" / "clinical_data_rough_compiled.xlsx"
F_NOS_X = LIT / "ROB_data" / "nos_reconciled_final.xlsx"
F_NOS_C = LIT / "ROB_data" / "nos_final_supplement.csv"
F_ET6 = ROOT / "04_manuscript" / "NatureMH" / "supplement" / "eTable_6_NOS.csv"
F_PROP = LIT / "quality_control_folder" / "nos_proposed_final_2026-11-17.csv"
EXCLUDED_STUDIES = ["Foland_Ross_2011", "de_Azevedo_Marques_Perico_2011", "Oertel-Knochel_2014",
                    "Nugent_2006_Medicated", "Nugent_2006_Nonmedicated", "Ohi_2022"]
HATTON_KEEP = {(-26, -71, -1), (54, -25, 22), (8, -60, 62), (21, -17, 62)}
BROSCH_KEEP = {(46, -36, 2)}
LOG = []
def log(file, study, field, old, new, reason):
    LOG.append(dict(file=file, study_id=study, field=field, old=old, new=new, reason=reason))
    print(f"  {file:28s} {study:32s} {field:26s} {str(old):>22s} -> {str(new):<22s} | {reason}")
def md5(p): return hashlib.md5(Path(p).read_bytes()).hexdigest()
def guard(live, frozen_name):
    fz = FROZEN / frozen_name
    assert fz.exists(), f"frozen copy missing: {fz}"
    assert md5(live) == md5(fz), f"{live.name} differs from its frozen copy: already edited? Restore from {fz} first."

# ---------------------------------------------------------------- coordinates
def apply_coords(df, target_name, edits):
    df = df.copy(); df["_k"] = list(zip(df.study_id, df.MNIX, df.MNIY, df.MNIZ))
    for e in edits.itertuples():
        if e.target not in ("both", target_name): continue
        s = e.study_id
        if e.op == "replace":
            k = (s, int(e.old_x), int(e.old_y), int(e.old_z)); m = df._k == k
            assert m.sum() == 1, f"{target_name}: {k} found {m.sum()} times"
            i = df.index[m][0]; df.loc[i, ["MNIX", "MNIY", "MNIZ"]] = [int(e.new_x), int(e.new_y), int(e.new_z)]
            log(target_name, s, "xyz", k[1:], (int(e.new_x), int(e.new_y), int(e.new_z)), e.reason_ref)
        elif e.op == "drop":
            k = (s, int(e.old_x), int(e.old_y), int(e.old_z)); m = df._k == k
            assert m.sum() == 1, f"{target_name}: {k} found {m.sum()} times"
            df = df[~m]; log(target_name, s, "row", k[1:], "DROPPED", e.reason_ref)
        elif e.op == "drop_one_duplicate":
            k = (s, int(e.old_x), int(e.old_y), int(e.old_z)); idx = df.index[df._k == k]
            assert len(idx) == 2, f"{target_name}: {k} found {len(idx)} times (expected 2)"
            df = df.drop(idx[1]); log(target_name, s, "row", k[1:], "DROPPED duplicate (1 of 2)", e.reason_ref)
        elif e.op == "add":
            new = (int(e.new_x), int(e.new_y), int(e.new_z)); assert ((df._k == (s,) + new).sum() == 0), f"{target_name}: {s}{new} already present"
            pos = df.index[df.study_id == s]; assert len(pos) > 0, f"{target_name}: study {s} absent, cannot add"
            row = pd.DataFrame([dict(study_id=s, MNIX=new[0], MNIY=new[1], MNIZ=new[2], _k=(s,) + new)])
            at = df.index.get_loc(pos[-1]) + 1
            df = pd.concat([df.iloc[:at], row, df.iloc[at:]], ignore_index=True)
            log(target_name, s, "row", "", f"ADDED {new}", e.reason_ref)
        elif e.op == "keep_only":
            keep = HATTON_KEEP if s == "Hatton_2013" else BROSCH_KEEP
            m = (df.study_id == s); have = {k[1:] for k in df._k[m]}
            assert keep <= have, f"{target_name}: {s} keep-set not all present: {keep - have}"
            dropm = m & ~df._k.map(lambda k: k[1:] in keep)
            for k in df._k[dropm]: log(target_name, s, "row", k[1:], "DROPPED", e.reason_ref)
            df = df[~dropm]
        elif e.op == "drop_study":
            m = df.study_id == s; assert m.sum() > 0, f"{target_name}: {s} absent"
            log(target_name, s, "study", f"{int(m.sum())} rows", "STUDY REMOVED", e.reason_ref); df = df[~m]
        else: raise ValueError(e.op)
    return df.drop(columns="_k").reset_index(drop=True)

def check_in_brain(df, label):
    import nibabel as nib, numpy as np
    img = nib.load(str(ROOT / "00_raw_data" / "atlases" / "MNI152_T1_2mm.nii.gz")); inv = np.linalg.inv(img.affine); dat = img.get_fdata()
    bad = []
    for r in df.itertuples():
        v = np.round(inv @ np.array([r.MNIX, r.MNIY, r.MNIZ, 1.0]))[:3].astype(int)
        if not (0 <= v[0] < dat.shape[0] and 0 <= v[1] < dat.shape[1] and 0 <= v[2] < dat.shape[2]) or dat[tuple(v)] <= 0: bad.append((r.study_id, r.MNIX, r.MNIY, r.MNIZ))
    print(f"  [{label}] coordinates outside the MNI152 T1 head (intensity 0): {len(bad)} {bad[:10]}")
    return bad

# ---------------------------------------------------------------- labels (DK)
def norm_labels(s): return [t.strip() for t in str(s).split(",") if t.strip()]
def apply_labels(df, edits):
    df = df.copy()
    for e in edits.itertuples():
        s = e.study_name; idx = df.index[df.study_name == s]; assert len(idx) >= 1, f"labels: {s} absent"
        if e.op == "dedupe_row":
            assert len(idx) == 2 and norm_labels(df.loc[idx[0], "regions"]) == norm_labels(df.loc[idx[1], "regions"]), f"{s}: not an exact duplicate pair"
            df = df.drop(idx[1]); log("ct_data.csv", s, "row", "2 rows", "duplicate row removed", e.reason_ref); continue
        if e.op == "drop_study":
            df = df.drop(idx); log("ct_data.csv", s, "study", f"{len(idx)} row", "STUDY REMOVED", e.reason_ref); continue
        assert len(idx) == 1, f"{s}: {len(idx)} rows"; i = idx[0]; cur = norm_labels(df.loc[i, "regions"])
        if e.op == "add":
            new = norm_labels(e.labels); dup = [x for x in new if x in cur]; assert not dup, f"{s}: already has {dup}"
            out = cur + new
        elif e.op == "remove":
            rem = norm_labels(e.labels); miss = [x for x in rem if x not in cur]; assert not miss, f"{s}: cannot remove {miss}"
            out = [x for x in cur if x not in rem]
        elif e.op == "rebuild": out = norm_labels(e.labels)
        elif e.op == "dedupe":
            out = list(dict.fromkeys(cur)); assert len(out) < len(cur), f"{s}: no duplicates to remove"
        else: raise ValueError(e.op)
        log("ct_data.csv", s, "regions", f"{len(cur)} labels", f"{len(out)} labels", e.reason_ref)
        for x in sorted(set(cur) - set(out)): log("ct_data.csv", s, "label", x, "removed", e.reason_ref)
        for x in [x for x in out if x not in cur]: log("ct_data.csv", s, "label", "", f"added {x}", e.reason_ref)
        df.loc[i, "regions"] = ", ".join(out)
    return df.reset_index(drop=True)

# ---------------------------------------------------------------- clinical workbook (openpyxl, in place)
def apply_clinical(wb, edits):
    ws = wb.active; hdr = [c.value for c in ws[1]]
    def col(name):
        hits = [i for i, h in enumerate(hdr) if h == name]; assert len(hits) == 1, f"header {name!r} found {len(hits)} times"; return hits[0] + 1
    sid = col("study_id"); rows = {ws.cell(r, sid).value: r for r in range(2, ws.max_row + 1)}
    for e in edits.itertuples():
        r = rows[e.study_id]; c = col(e.column); cur = ws.cell(r, c).value
        old = "" if pd.isna(e.old) else e.old; new = None if pd.isna(e.new) else e.new
        cur_s = "" if cur is None else cur
        assert str(cur_s) == str(old) or (cur_s != "" and float(cur_s) == float(old)), f"clinical {e.study_id}.{e.column}: expected {old!r}, found {cur!r}"
        ws.cell(r, c).value = new; log("clinical.xlsx", e.study_id, e.column, cur, new, e.reason_ref)
    for s in EXCLUDED_STUDIES:
        r = rows[s]; ws.delete_rows(r); rows = {ws.cell(rr, sid).value: rr for rr in range(2, ws.max_row + 1)}
        log("clinical.xlsx", s, "row", "", "ROW REMOVED", "audit §4/§5 exclusion")
    return ws.max_row - 1

# ---------------------------------------------------------------- NOS
ITEM_EDITS = {  # audit §8, as (item column, from, to): studies
    ("7_MCC", 1, 0): ["Hatton_2013", "Ambrosi_2013", "Fung_2015", "Wilke_2004", "Seyedi_2020", "Watson_2012", "Molina_2011", "Delvecchio_2019", "Altamura_2018_NP", "Altamura_2018_P", "Adleman_2012"],
    ("1_Representativeness", 1, 0): ["Narita_2011_Rapid", "Altamura_2018_P", "Altamura_2018_NP", "Gao_2021_P", "Gao_2021_NP", "Stanfield_2009", "McIntosh_2004", "Lu_2021_familial_BD", "Lu_2021_nonfamilial_BD", "Singh_2012", "Watson_2012", "Wang_2021"],
    ("1_Representativeness", 0, 1): ["Molina_2011", "Li_2011", "Almedia_2010", "Alonso_Lana_2016"],
    ("2_Diagnosis", 1, 0): ["Porta-Casteras_2024", "Farrow_2005"],
    ("3_Ctrl_Screening", 0, 1): ["Wang_2011"], ("3_Ctrl_Screening", 1, 0): ["Abe_2016_BD1", "Abe_2016_BD2"],
    ("4_Ctrl_Community", 0, 1): ["Olvera_2014", "Li_2020"], ("4_Ctrl_Community", 1, 0): ["Li_2011", "Xiao_2020_euthymia", "Xiao_2020_mania"],
    ("5_N_ge_30", 0, 1): ["Li_2019"], ("6_Age_Sex_Controlled", 0, 1): ["Wang_2019"],
}
ITEMS = ["1_Representativeness", "2_Diagnosis", "3_Ctrl_Screening", "4_Ctrl_Community", "5_N_ge_30", "6_Age_Sex_Controlled", "7_MCC", "8_Coords_in_DB"]
def band(t): return "High" if t >= 6 else ("Fair" if t >= 4 else "Low")
def build_nos(v1, prop):
    v1 = v1.set_index("study_id"); prop = prop.set_index("study_id")
    assert list(v1.index) == list(prop.index), "proposal rows differ from v1"
    # the proposal must equal v1 + exactly the §8 item edits
    expect = v1[ITEMS].copy()
    for (item, a, b), studies in ITEM_EDITS.items():
        for s in studies:
            assert expect.loc[s, item] == a, f"NOS {s}.{item}: v1 value {expect.loc[s, item]} != expected {a}"
            expect.loc[s, item] = b
    keep = [s for s in v1.index if s not in EXCLUDED_STUDIES]  # the proposal also edits the excluded (moot) rows; compare retained rows only
    diff = (expect.loc[keep] != prop.loc[keep, ITEMS]); assert not diff.values.any(), f"proposal differs from §8 edits at: {[(keep[i], ITEMS[c]) for i, c in zip(*diff.values.nonzero())]}"
    # band rule must reproduce v1's own bands
    assert (v1.nos_total.map(band) == v1.quality).all(), "band rule does not reproduce v1 quality bands"
    out = prop[ITEMS].copy(); out["nos_total"] = out[ITEMS].sum(axis=1); out["quality"] = out.nos_total.map(band)
    for s in v1.index:
        for item in ITEMS:
            if v1.loc[s, item] != out.loc[s, item]: log("NOS", s, item, v1.loc[s, item], out.loc[s, item], "audit §8")
        if v1.loc[s, "quality"] != out.loc[s, "quality"]: log("NOS", s, "quality", v1.loc[s, "quality"], out.loc[s, "quality"], "recomputed band")
    out = out.drop(index=EXCLUDED_STUDIES)
    for s in EXCLUDED_STUDIES: log("NOS", s, "row", "", "ROW REMOVED", "audit §4/§5 exclusion")
    return out.reset_index()

def main():
    print("== guard: live files must equal their frozen copies")
    for live, fz in [(F_WT, "coordinates_with_thal.csv"), (F_CO, "coordinates.csv"), (F_TH, "thalamus_coordinates.xlsx"), (F_CT, "data.csv"), (F_CL, "clinical_data_rough_compiled.xlsx"), (F_NOS_X, "nos_reconciled_final.xlsx"), (F_NOS_C, "nos_final_supplement.csv"), (F_ET6, "eTable_6_NOS.csv")]:
        guard(live, fz)
    ce = pd.read_csv(HERE / "v2_edits_coordinates.csv"); le = pd.read_csv(HERE / "v2_edits_labels.csv"); cle = pd.read_csv(HERE / "v2_edits_clinical.csv")

    print("\n== coordinates_with_thal.csv"); wt = pd.read_csv(F_WT); n0 = len(wt)
    wt2 = apply_coords(wt, "with_thal", ce)
    print("\n== coordinates.csv"); co = pd.read_csv(F_CO, encoding="utf-8-sig").dropna(how="all"); co[["MNIX", "MNIY", "MNIZ"]] = co[["MNIX", "MNIY", "MNIZ"]].astype(int); m0 = len(co)
    co2 = apply_coords(co, "coordinates", ce)
    print("\n== thalamus_coordinates.xlsx"); th = pd.read_excel(F_TH)
    for e in ce[(ce.target == "with_thal") & (ce.op == "add")].itertuples():
        th = pd.concat([th, pd.DataFrame([dict(study_id=e.study_id, X=int(e.new_x), Y=int(e.new_y), Z=int(e.new_z), new_old=1)])], ignore_index=True)
        log("thalamus_coordinates.xlsx", e.study_id, "row", "", f"ADDED ({int(e.new_x)}, {int(e.new_y)}, {int(e.new_z)}) new_old=1", e.reason_ref)
    for e in ce[(ce.study_id == "Lochhead_2004_optimized") & (ce.op == "drop")].itertuples():
        k = (th.study_id == e.study_id) & (th.X == int(e.old_x)) & (th.Y == int(e.old_y)) & (th.Z == int(e.old_z)); assert k.sum() == 1
        th = th[~k]; log("thalamus_coordinates.xlsx", e.study_id, "row", (int(e.old_x), int(e.old_y), int(e.old_z)), "DROPPED", e.reason_ref)
    print("\n== ct_studies/data.csv"); ct = pd.read_csv(F_CT, encoding="utf-8-sig"); ct2 = apply_labels(ct, le)
    print("\n== clinical workbook"); wb = openpyxl.load_workbook(F_CL); n_clin = apply_clinical(wb, cle)
    print("\n== NOS"); nos2 = build_nos(pd.read_excel(F_NOS_X), pd.read_csv(F_PROP))
    # the two csv tables carry the merged-table ids (_thal suffix for the nine thalamic studies); values must equal the xlsx
    thal_map = {}
    for f, name in [(F_NOS_C, "nos_final_supplement.csv"), (F_ET6, "eTable_6_NOS.csv")]:
        a = pd.read_csv(f); b = pd.read_excel(F_NOS_X)
        assert list(a.study_id.str.replace("_thal$", "", regex=True)) == list(b.study_id), f"{name}: ids differ from xlsx beyond the _thal suffix"
        assert a.drop(columns="study_id").equals(b.drop(columns="study_id")), f"{name}: values differ from nos_reconciled_final.xlsx in v1 — stop"
        thal_map = dict(zip(b.study_id, a.study_id))
    nos2_csv = nos2.copy(); nos2_csv["study_id"] = nos2_csv.study_id.map(thal_map)

    print("\n== checks")
    removed_rows = n0 - len(wt2); print(f"  with_thal: {n0} -> {len(wt2)} rows, {wt.study_id.nunique()} -> {wt2.study_id.nunique()} studies")
    print(f"  coordinates: {m0} -> {len(co2)} rows, {co.study_id.nunique()} -> {co2.study_id.nunique()} studies")
    assert not wt2.duplicated().any() and not co2.duplicated().any(), "duplicate rows remain"
    thal_rows = set(map(tuple, th[th.new_old == 1][["study_id", "X", "Y", "Z"]].values.tolist()))
    wt_rows = set(map(tuple, wt2[["study_id", "MNIX", "MNIY", "MNIZ"]].values.tolist())); co_rows = set(map(tuple, co2[["study_id", "MNIX", "MNIY", "MNIZ"]].values.tolist()))
    extra_in_co = {r for r in co_rows - wt_rows if r[0] in set(wt2.study_id)}; assert not extra_in_co, f"rows in coordinates.csv but not with_thal: {extra_in_co}"
    only_wt = wt_rows - co_rows; print(f"  rows only in with_thal (thalamic): {len(only_wt)}; of which flagged new_old=1 in the thalamus workbook: {len(only_wt & thal_rows)}")
    print(f"  Delvecchio/Chen thalamic rows in with_thal: {('Delvecchio_2019',24,-24,-7) in wt_rows}, {('Chen_2012',-21,-34,0) in wt_rows}")
    b1 = check_in_brain(wt2, "with_thal"); b2 = check_in_brain(co2, "coordinates")
    unchanged = set(wt.study_id) - set(ce.study_id)
    same = all((wt[wt.study_id == s].reset_index(drop=True).equals(wt2[wt2.study_id == s].reset_index(drop=True))) for s in unchanged)
    print(f"  untouched coordinate studies identical to v1: {same} ({len(unchanged)} studies)")
    print(f"  ct data.csv: {len(ct)} -> {len(ct2)} rows, unique study_name {ct2.study_name.nunique()}; duplicates in any label list: {[s for s in ct2.study_name if len(norm_labels(ct2.set_index('study_name').loc[s,'regions'])) != len(set(norm_labels(ct2.set_index('study_name').loc[s,'regions'])))]}")
    print(f"  clinical rows: {n_clin}; NOS rows: {len(nos2)}; NOS totals = item sums: {(nos2[ITEMS].sum(axis=1) == nos2.nos_total).all()}")
    assert set(wt2.study_id).isdisjoint(EXCLUDED_STUDIES) and set(ct2.study_name).isdisjoint(EXCLUDED_STUDIES)
    pd.DataFrame(LOG).to_csv(LOGDIR / "v2_edit_log.csv", index=False); print(f"\n  edit log: {LOGDIR/'v2_edit_log.csv'} ({len(LOG)} lines)")
    if DRY: print("\nDRY RUN: nothing written."); return
    wt2.to_csv(F_WT, index=False); co2.to_csv(F_CO, index=False); th.to_excel(F_TH, index=False); ct2.to_csv(F_CT, index=False)
    wb.save(F_CL); nos2.to_excel(F_NOS_X, index=False); nos2_csv.to_csv(F_NOS_C, index=False); nos2_csv.to_csv(F_ET6, index=False)
    with open(LOGDIR / "A2_v2_md5.txt", "w") as fh:
        for p in [F_WT, F_CO, F_TH, F_CT, F_CL, F_NOS_X, F_NOS_C, F_ET6]: fh.write(f"{md5(p)}  {p.relative_to(ROOT)}\n")
    print("  written.")
main()
