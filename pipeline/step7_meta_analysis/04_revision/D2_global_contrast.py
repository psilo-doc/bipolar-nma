#!/usr/bin/env python3
"""
Workstream D2 — global (omnibus) subgroup contrasts, added 8 Nov 2026.

Rationale: several Table 3 contrasts shift all regions in the same direction (e.g. predominantly euthymic vs
symptomatic: lower in 13 of 13 regions). A per-region FDR table is 13 under-powered tests of what is one
hypothesis, and its q-values depend on the composition of the family. This script tests the hypothesis at the
level it occurs: each study's mean |Z| across the 7 Yeo networks ("level7") and across all 13 regions
("level13") as a single outcome per contrast, with the same WLS / Freedman–Lane permutation machinery,
seeds and covariate models as D_table3_permutation.py. One test per contrast and outcome — no family.

Output: <outdir>/global_contrasts.csv, <outdir>/global_contrasts_settings.json
Usage:  python3 D2_global_contrast.py --input <merged csv> --seed-volume <csv> --outdir <dir> --n-perm 100000 --seed 42
"""
import argparse, json
from pathlib import Path
import numpy as np, pandas as pd, statsmodels.api as sm
from D_table3_permutation import (YEO, SUBCORT, norm_id, add_combined, derive_groups, freedman_lane_p, contrast_rng)

def one(df, w, label, g01, y, covars, n_perm, seed, outcome, rows, min_n=6):
    m = y.notna() & g01.notna() & (w > 0)
    if m.sum() < min_n or g01[m].nunique() < 2: return
    yy = y[m].to_numpy(float); gg = g01[m].to_numpy(float); ww = w[m].to_numpy(float)
    X = np.column_stack([np.ones_like(gg), gg])
    res = sm.WLS(yy, X, weights=ww).fit(cov_type="HC3"); ci = res.conf_int()[1]
    b, p = freedman_lane_p(yy, X, ww, 1, n_perm, contrast_rng(seed, label, outcome, "global_unadj"))
    row = dict(contrast=label, outcome=outcome, n=int(m.sum()), k_group0=int((gg == 0).sum()), k_group1=int((gg == 1).sum()),
               beta=float(res.params[1]), ci_lo=float(ci[0]), ci_hi=float(ci[1]), p_hc3=float(res.pvalues[1]), p_perm=float(p))
    for tag, cv in [("adj", covars), ("adj_age", covars + ["age_patients"])]:
        if not cv or (tag == "adj_age" and label.startswith("Age")): 
            row.update({f"n_{tag}": np.nan, f"beta_{tag}": np.nan, f"p_{tag}_perm": np.nan}); continue
        m2 = m.copy()
        for c in cv: m2 &= pd.to_numeric(df[c], errors="coerce").notna()
        if m2.sum() < min_n or g01[m2].nunique() < 2:
            row.update({f"n_{tag}": int(m2.sum()), f"beta_{tag}": np.nan, f"p_{tag}_perm": np.nan}); continue
        y2 = y[m2].to_numpy(float); g2 = g01[m2].to_numpy(float); w2 = w[m2].to_numpy(float)
        C = np.column_stack([pd.to_numeric(df.loc[m2, c], errors="coerce").to_numpy(float) for c in cv]); C = (C - C.mean(0)) / np.where(C.std(0) > 0, C.std(0), 1.0)
        X2 = np.column_stack([np.ones_like(g2), g2, C])
        b2, p2 = freedman_lane_p(y2, X2, w2, 1, n_perm, contrast_rng(seed, label, outcome, "global_" + tag))
        row.update({f"n_{tag}": int(m2.sum()), f"beta_{tag}": float(sm.WLS(y2, X2, weights=w2).fit().params[1]), f"p_{tag}_perm": float(p2)})
    rows.append(row)

def main(a):
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(a.input); df["study_id"] = df["study_id"].astype(str)
    nets = add_combined(df, YEO); subc = add_combined(df, SUBCORT); df = derive_groups(df)
    df["level7"] = df[nets].mean(axis=1); df["level13"] = df[nets + subc].mean(axis=1)
    covars = []
    if a.seed_volume:
        sv = pd.read_csv(a.seed_volume); sv["_k"] = sv["study_id"].map(norm_id); df["_k"] = df["study_id"].map(norm_id)
        df = df.merge(sv[["_k", "seed_vox"]], on="_k", how="left"); df["log_seed_vox"] = np.log(pd.to_numeric(df["seed_vox"], errors="coerce")); covars = ["log_seed_vox"]
    w_all = pd.to_numeric(df["n_patients"], errors="coerce").fillna(0.0)
    dm = df[pd.to_numeric(df["main_analysis"], errors="coerce").fillna(0).eq(1)].copy(); ds = df[pd.to_numeric(df["subtype_analysis"], errors="coerce").fillna(0).eq(1)].copy()
    wm, ws = w_all[dm.index], w_all[ds.index]
    pm = dm["_PredMoodGroup"]; ages = pd.to_numeric(dm["age_patients"], errors="coerce")
    contrasts = [(ds, ws, "BD1_vs_AllOtherBD_Other-vs-BD1", pd.to_numeric(ds["dominate_bd_type_1_other"], errors="coerce").map({1: 0.0, 2: 1.0}))]
    for name, dd, ww, ser in [("BDType123", ds, ws, ds["_BDTypeGroup123"]), ("MoodState", dm, wm, dm["_MoodStateGroup"]), ("PredMood", dm, wm, dm["_PredMoodGroup"]), ("Age3", dm, wm, dm["_Age3Group"])]:
        cats = sorted(ser.dropna().unique().tolist())
        for i in range(len(cats)):
            for j in range(i + 1, len(cats)):
                contrasts.append((dd, ww, f"{name}_{cats[j]}-vs-{cats[i]}", ser.map({cats[i]: 0.0, cats[j]: 1.0})))
    contrasts += [(dm, wm, "PredMood_PredEuthymic-vs-AllOther", pm.map(lambda v: 1.0 if v == "PredEuthymic" else (0.0 if pd.notna(v) else np.nan))),
                  (dm, wm, "PredMood_PredEuthymic-vs-DepressedOrMania", pm.map({"PredEuthymic": 1.0, "PredDepressed": 0.0, "PredMania": 0.0})),
                  (dm, wm, "Age40_>=40-vs-<40_1.0-vs-0.0", dm["_Age40Group"].map({"<40": 0.0, ">=40": 1.0})),
                  (dm, wm, "Age25_>25-vs-<=25", ages.map(lambda v: np.nan if pd.isna(v) else (0.0 if v <= 25 else 1.0))),
                  (dm, wm, "PsychosisRecruited_Yes-vs-No", dm["_Psychosis"].map({"No": 0.0, "Yes": 1.0}))]
    rows = []
    for dd, ww, label, g01 in contrasts:
        for outcome in ["level7", "level13"]:
            one(dd, ww, label, g01, dd[outcome], covars, a.n_perm, a.seed, outcome, rows)
    res = pd.DataFrame(rows); res.to_csv(out / "global_contrasts.csv", index=False)
    json.dump(dict(input=str(a.input), seed_volume=a.seed_volume, n_perm=a.n_perm, seed=a.seed, outcomes=["level7 = mean |Z| over 7 Yeo networks", "level13 = mean over 7 networks + 6 subcortical"],
                   method="WLS (n_patients weights); Freedman-Lane permutation; per-contrast RNG; one test per contrast and outcome (no multiplicity across regions)"),
              open(out / "global_contrasts_settings.json", "w"), indent=2)
    print(res[res.p_perm < 0.1][["contrast", "outcome", "k_group0", "k_group1", "beta", "ci_lo", "ci_hi", "p_perm", "p_adj_perm", "p_adj_age_perm"]].round(4).to_string(index=False)); print(f"[OK] {out}")

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True); ap.add_argument("--seed-volume", default=None); ap.add_argument("--outdir", required=True)
    ap.add_argument("--n-perm", type=int, default=100000); ap.add_argument("--seed", type=int, default=42)
    main(ap.parse_args())
