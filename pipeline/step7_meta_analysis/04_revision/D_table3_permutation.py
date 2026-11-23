#!/usr/bin/env python3
"""
Workstream D — Table 3 subgroup contrasts with exact (permutation) inference.

Reproduces the submitted Table 3 contrasts (WLS, n_patients weights, OLS p) from
cbnm_meta_v2_thal.py, then adds for every contrast x network:
  * HC3 robust p
  * label-permutation p (Freedman–Lane, >= n_perm permutations), unadjusted
  * label-permutation p adjusted for seed extent (log seed volume) — R1 M2 sensitivity
    (Freedman–Lane with covariates)
  * 95% CI for every beta (HC3 robust Wald), unadjusted and adjusted
  * k per group, FDR q within contrast for each p

Reproducibility (rev1, 4 Nov 2026): every contrast x region x model draws its permutations
from its own generator seeded from (--seed, contrast, region, model), so a result never
depends on which other contrasts ran or on their sample sizes. Permutations are generated in
chunks to keep memory flat at large --n-perm (100,000 recommended for the final table).

Inputs : merged_zstats_clinical_with_thal.csv (from step 2), seed_volume_by_study.csv (optional)
Output : <outdir>/table3_permutation.csv  (one row per contrast x network)
         <outdir>/table3_permutation_summary.csv (counts surviving q<.05 under each inference)
         <outdir>/table3_permutation_settings.json

Usage:
  python3 D_table3_permutation.py --input ../../../03_final_results/merged_zstats_clinical_with_thal.csv \
      --seed-volume ../../../04_manuscript/NatureMH/Revision_One/seed_volume_by_study.csv \
      --outdir ../../../03_final_results/revision_D_table3 --n-perm 10000 --seed 42
"""
import argparse, json, re, zlib
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import fdrcorrection

YEO = ["Visual", "Somatomotor", "DorsalAttention", "VentralAttention", "Limbic", "Control", "Default"]
SUBCORT = ["Thalamus", "Caudate", "Putamen", "Pallidum", "Hippocampus", "Amygdala"]


# ----------------------------------------------------------------------------- helpers
def norm_id(s):
    s = str(s).strip().lower()
    s = re.sub(r"_thal$", "", s)
    s = re.sub(r"[\s\-]+", "_", s)
    return re.sub(r"_+", "_", s).strip("_.")


def fdr(p):
    p = pd.Series(p, dtype=float)
    q = pd.Series(np.nan, index=p.index)
    m = p.notna()
    if m.sum() > 0:
        q[m] = fdrcorrection(p[m].values)[1]
    return q


def add_combined(df, names):
    out = []
    for n in names:
        cols = [c for c in (f"L_{n}", f"R_{n}") if c in df.columns]
        if cols:
            df[n] = df[cols].mean(axis=1, skipna=True)
            out.append(n)
    return out


def derive_groups(df):
    ages = pd.to_numeric(df["age_patients"], errors="coerce")
    df["_Age40Group"] = np.where(ages >= 40, ">=40", np.where(ages < 40, "<40", None))
    df["_Age3Group"] = np.where(ages <= 20, "0-20", np.where(ages < 40, "21-40", np.where(ages >= 40, ">=40", None)))
    df["_BDTypeGroup123"] = pd.to_numeric(df["dominate_bd_type_1_2_combined"], errors="coerce").map({1: "BD1", 2: "BD2", 3: "Combined"})
    df["_BDTypeGroupOther"] = pd.to_numeric(df["dominate_bd_type_1_other"], errors="coerce").map({1: "BD1", 2: "Other"})
    df["_MoodStateGroup"] = pd.to_numeric(df["mood_state_recruited"], errors="coerce").map({1: "Depressed", 2: "Euthymic", 3: "Mania/Hypomania", 4: "NR/Combined"})
    df["_PredMoodGroup"] = pd.to_numeric(df["predominate_mood"], errors="coerce").map({1: "PredDepressed", 2: "PredEuthymic", 3: "PredMania", 4: "PredCombined"})
    df["_Psychosis"] = pd.to_numeric(df["psychosis_recruited"], errors="coerce").map({0: "No", 1: "Yes"})
    return df


def wls_fit(y, X, w):
    """Closed-form WLS. Returns beta, and the hat row for coefficient 1 (group) for fast permutation."""
    Xw = X * w[:, None]
    XtWX = X.T @ Xw
    XtWX_inv = np.linalg.pinv(XtWX)
    H = XtWX_inv @ Xw.T          # p x n ; beta = H @ y
    beta = H @ y
    return beta, H, XtWX_inv


def contrast_rng(seed, *tags):
    """Deterministic per-(contrast, region, model) generator: independent of run order."""
    key = "|".join(str(t) for t in tags)
    return np.random.default_rng([int(seed), zlib.crc32(key.encode("utf-8"))])


def freedman_lane_p(y, X_full, w, group_col, n_perm, rng, chunk=20000):
    """
    Permutation p for the coefficient `group_col` of X_full under Freedman–Lane:
    fit the reduced model (all columns except group_col), permute its residuals,
    add back the reduced fit, refit the full model; p = P(|beta*| >= |beta_obs|).
    All fits are weighted (WLS) with weights w. Vectorised: one matrix product for all perms.
    """
    n = len(y)
    keep = [j for j in range(X_full.shape[1]) if j != group_col]
    X_red = X_full[:, keep]
    beta_full, H_full, _ = wls_fit(y, X_full, w)
    b_obs = beta_full[group_col]
    beta_red, H_red, _ = wls_fit(y, X_red, w)
    fit_red = X_red @ beta_red
    resid = y - fit_red
    h = H_full[group_col]
    n_ge = 0; done = 0
    while done < n_perm:                                     # chunked to bound memory
        m = min(chunk, n_perm - done)
        perms = np.argsort(rng.random((m, n)), axis=1)       # m x n permutation indices
        b_star = (fit_red[None, :] + resid[perms]) @ h       # m
        n_ge += int(np.sum(np.abs(b_star) >= np.abs(b_obs)))
        done += m
    p = (n_ge + 1) / (n_perm + 1)
    return b_obs, p


def run_contrast(df, cols, w, label, g01, covars, n_perm, seed, rows, min_n=6):
    """g01: Series of 0/1 (NaN excluded). covars: list of column names (already numeric) for adjusted model."""
    for col in cols:
        x = pd.to_numeric(df[col], errors="coerce")
        m = x.notna() & g01.notna() & (w > 0)
        if m.sum() < min_n or g01[m].nunique() < 2:
            continue
        y = x[m].to_numpy(float); gg = g01[m].to_numpy(float); ww = w[m].to_numpy(float)
        X = np.column_stack([np.ones_like(gg), gg])
        # --- submitted inference (WLS, conventional SE) + HC3
        res = sm.WLS(y, X, weights=ww).fit()
        res_hc3 = sm.WLS(y, X, weights=ww).fit(cov_type="HC3")
        b_perm, p_perm = freedman_lane_p(y, X, ww, 1, n_perm, contrast_rng(seed, label, col, "unadj"))
        ci = res_hc3.conf_int(alpha=0.05)[1]
        row = dict(contrast=label, region=col, n=int(m.sum()),
                   k_group0=int((gg == 0).sum()), k_group1=int((gg == 1).sum()),
                   beta=float(res.params[1]), ci_lo=float(ci[0]), ci_hi=float(ci[1]),
                   p_ols=float(res.pvalues[1]), p_hc3=float(res_hc3.pvalues[1]),
                   p_perm=float(p_perm))
        # --- adjusted model
        madj = m.copy()
        for c in covars:
            madj &= pd.to_numeric(df[c], errors="coerce").notna()
        if madj.sum() >= min_n and g01[madj].nunique() == 2:
            y2 = x[madj].to_numpy(float); g2 = g01[madj].to_numpy(float); w2 = w[madj].to_numpy(float)
            C = np.column_stack([pd.to_numeric(df.loc[madj, c], errors="coerce").to_numpy(float) for c in covars])
            C = (C - C.mean(0)) / np.where(C.std(0) > 0, C.std(0), 1.0)
            X2 = np.column_stack([np.ones_like(g2), g2, C])
            res2 = sm.WLS(y2, X2, weights=w2).fit(cov_type="HC3")
            b2, p2 = freedman_lane_p(y2, X2, w2, 1, n_perm, contrast_rng(seed, label, col, "adj"))
            ci2 = res2.conf_int(alpha=0.05)[1]
            row.update(n_adj=int(madj.sum()), beta_adj=float(res2.params[1]), ci_lo_adj=float(ci2[0]), ci_hi_adj=float(ci2[1]),
                       p_adj_hc3=float(res2.pvalues[1]), p_adj_perm=float(p2))
        else:
            row.update(n_adj=int(madj.sum()), beta_adj=np.nan, ci_lo_adj=np.nan, ci_hi_adj=np.nan, p_adj_hc3=np.nan, p_adj_perm=np.nan)
        # --- second adjusted model: seed extent + mean age (R3-m2), skipped for age contrasts
        if not label.startswith("Age"):
            cov2 = covars + ["age_patients"]
            m2 = m.copy()
            for c in cov2:
                m2 &= pd.to_numeric(df[c], errors="coerce").notna()
            if m2.sum() >= min_n and g01[m2].nunique() == 2:
                y3 = x[m2].to_numpy(float); g3 = g01[m2].to_numpy(float); w3 = w[m2].to_numpy(float)
                C3 = np.column_stack([pd.to_numeric(df.loc[m2, c], errors="coerce").to_numpy(float) for c in cov2])
                C3 = (C3 - C3.mean(0)) / np.where(C3.std(0) > 0, C3.std(0), 1.0)
                X3 = np.column_stack([np.ones_like(g3), g3, C3])
                res3 = sm.WLS(y3, X3, weights=w3).fit(cov_type="HC3")
                b3, p3 = freedman_lane_p(y3, X3, w3, 1, n_perm, contrast_rng(seed, label, col, "adj_age"))
                row.update(n_adj_age=int(m2.sum()), beta_adj_age=float(res3.params[1]), p_adj_age_hc3=float(res3.pvalues[1]), p_adj_age_perm=float(p3))
            else:
                row.update(n_adj_age=int(m2.sum()), beta_adj_age=np.nan, p_adj_age_hc3=np.nan, p_adj_age_perm=np.nan)
        rows.append(row)


def pairwise(df, cols, w, name, series, covars, n_perm, seed, rows):
    cats = sorted(series.dropna().unique().tolist())
    for i in range(len(cats)):
        for j in range(i + 1, len(cats)):
            gi, gj = cats[i], cats[j]
            g01 = series.map({gi: 0.0, gj: 1.0})
            run_contrast(df, cols, w, f"{name}_{gj}-vs-{gi}", g01, covars, n_perm, seed, rows)


# ----------------------------------------------------------------------------- main
def main(a):
    rng = a.seed   # per-contrast generators are derived from this seed (see contrast_rng)
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(a.input)
    df["study_id"] = df["study_id"].astype(str)
    net_cols = add_combined(df, YEO) + add_combined(df, SUBCORT)
    df = derive_groups(df)

    # covariates: log seed volume, n foci (seed extent only)
    covars = []
    if a.seed_volume:
        sv = pd.read_csv(a.seed_volume)
        sv["_k"] = sv["study_id"].map(norm_id)
        df["_k"] = df["study_id"].map(norm_id)
        df = df.merge(sv[["_k", "seed_vox", "n_peaks"]], on="_k", how="left")
        df["log_seed_vox"] = np.log(pd.to_numeric(df["seed_vox"], errors="coerce"))
        df["n_foci"] = pd.to_numeric(df["n_peaks"], errors="coerce")
        covars += ["log_seed_vox"]
        print(f"[INFO] seed volume matched for {df['seed_vox'].notna().sum()}/{len(df)} studies; "
              f"unmatched: {df.loc[df['seed_vox'].isna(), 'study_id'].tolist()}")
    w_all = pd.to_numeric(df["n_patients"], errors="coerce").fillna(0.0)
    main_m = pd.to_numeric(df["main_analysis"], errors="coerce").fillna(0).eq(1)
    sub_m = pd.to_numeric(df["subtype_analysis"], errors="coerce").fillna(0).eq(1)
    dm, ds = df[main_m].copy(), df[sub_m].copy()
    wm, ws = w_all[main_m], w_all[sub_m]
    print(f"[INFO] studies: all {len(df)} | main {len(dm)} | subtype {len(ds)} | networks {len(net_cols)} | perms {a.n_perm} | seed {a.seed}")

    rows = []
    # subtype contrasts (SUBTYPE set) — same labels as submitted subgroup_tests.csv
    run_contrast(ds, net_cols, ws, "BD1_vs_AllOtherBD_Other-vs-BD1",
                 pd.to_numeric(ds["dominate_bd_type_1_other"], errors="coerce").map({1: 0.0, 2: 1.0}), covars, a.n_perm, rng, rows)
    pairwise(ds, net_cols, ws, "BDType123", ds["_BDTypeGroup123"], covars, a.n_perm, rng, rows)
    # main-set contrasts
    pairwise(dm, net_cols, wm, "MoodState", dm["_MoodStateGroup"], covars, a.n_perm, rng, rows)
    pairwise(dm, net_cols, wm, "PredMood", dm["_PredMoodGroup"], covars, a.n_perm, rng, rows)
    pm = dm["_PredMoodGroup"]
    run_contrast(dm, net_cols, wm, "PredMood_PredEuthymic-vs-AllOther", pm.map(lambda v: 1.0 if v == "PredEuthymic" else (0.0 if pd.notna(v) else np.nan)), covars, a.n_perm, rng, rows)
    run_contrast(dm, net_cols, wm, "PredMood_PredEuthymic-vs-DepressedOrMania", pm.map({"PredEuthymic": 1.0, "PredDepressed": 0.0, "PredMania": 0.0}), covars, a.n_perm, rng, rows)
    pairwise(dm, net_cols, wm, "Age3", dm["_Age3Group"], covars, a.n_perm, rng, rows)
    run_contrast(dm, net_cols, wm, "Age40_>=40-vs-<40_1.0-vs-0.0", dm["_Age40Group"].map({"<40": 0.0, ">=40": 1.0}), covars, a.n_perm, rng, rows)
    # protocol-planned paediatric sensitivity: mean age <=25 vs >25
    ages25 = pd.to_numeric(dm["age_patients"], errors="coerce")
    run_contrast(dm, net_cols, wm, "Age25_>25-vs-<=25", ages25.map(lambda v: np.nan if pd.isna(v) else (0.0 if v <= 25 else 1.0)), covars, a.n_perm, rng, rows)
    run_contrast(dm, net_cols, wm, "PsychosisRecruited_Yes-vs-No", dm["_Psychosis"].map({"No": 0.0, "Yes": 1.0}), covars, a.n_perm, rng, rows)

    res = pd.DataFrame(rows)
    for p in ["p_ols", "p_hc3", "p_perm", "p_adj_hc3", "p_adj_perm", "p_adj_age_hc3", "p_adj_age_perm"]:
        if p in res.columns:
            res["q_" + p[2:]] = res.groupby("contrast", group_keys=False)[p].apply(fdr)
    res.to_csv(out / "table3_permutation.csv", index=False)

    summ = (res.assign(**{f"sig_{c[2:]}": res[c] < 0.05 for c in ["q_ols", "q_hc3", "q_perm", "q_adj_hc3", "q_adj_perm"]})
               .groupby("contrast")[[f"sig_{s}" for s in ["ols", "hc3", "perm", "adj_hc3", "adj_perm"]]].sum().astype(int))
    summ.loc["TOTAL"] = summ.sum()
    summ.to_csv(out / "table3_permutation_summary.csv")
    json.dump(dict(input=str(a.input), seed_volume=a.seed_volume, n_perm=a.n_perm, seed=a.seed, covariates=covars,
                   networks=net_cols, n_rows=len(res), ci="95% HC3 robust Wald CI for beta (ci_lo/ci_hi; ci_lo_adj/ci_hi_adj)",
                   rng="per contrast x region x model generator seeded from (seed, contrast, region, model) via crc32",
                   method="Freedman-Lane label permutation on WLS (n_patients weights); FDR within contrast"),
              open(out / "table3_permutation_settings.json", "w"), indent=2)
    print(summ.to_string()); print(f"[OK] {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--seed-volume", default=None)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--n-perm", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=42)
    main(ap.parse_args())
