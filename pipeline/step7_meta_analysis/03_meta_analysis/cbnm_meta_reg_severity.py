#!/usr/bin/env python3
"""
Standalone meta-regression of Yeo network convergence
against harmonized depression and mania severity using
WITHIN-STUDY standardization (mean / SD).

This script:
1) Computes standardized mean scores per study (mean / SD)
2) Harmonizes across scales using a pre-specified priority
3) Restricts analyses to Yeo networks ONLY
4) Runs weighted least-squares meta-regression
5) Applies FDR correction
6) Reports missing SDs

Independent of cbnm_meta_v2.py
"""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import fdrcorrection

# ======================= CONFIG =======================

DEPRESSION_SCALES_PRIORITY = [
    ("HDRS_mean", "HDRS_sd"),
    ("HDRS_24_mean", "HDRS_24_sd"),
    ("MADRS_mean", "MADRS_sd"),
    ("BDI_mean", "BDI_sd"),
    ("IDS_mean", "IDS_sd"),
    ("DRS", "DRS_sd"),
    ("CDRS_mean", "CDRS_sd"),
    ("DASS_mean", "DASS_sd"),
    ("MFQ", "MFQ_sd"),
]

MANIA_SCALES_PRIORITY = [
    ("YMRS_mean", "YMRS_sd"),
    ("MRS", "MRS_sd"),
]

PSYCHOSIS_SCALES_PRIORITY = [
    ("PANSS_positive", "PANSS_positive_sd"),
]

TARGET_REGIONS = [
    "L_Visual",
    "R_Visual",
    "L_DorsalAttention",
    "R_DorsalAttention",
    "R_Control",
    "L_Control",
    "L_Somatomotor",
    "L_VentralAttention",
    "L_Default",
    "R_VentralAttention",
    "R_Somatomotor",
    "R_Default",
    "R_Caudate",
    "R_Hippocampus",
    "L_Putamen",
    "R_Putamen",
    "L_Hippocampus",
    "L_Caudate",
    "L_Amygdala",
    "R_Limbic",
    "L_Limbic",
    "R_Amygdala",
]

MIN_N = 8  # minimum number of studies per regression

# =====================================================


def standardized_mean(mean, sd):
    mean = pd.to_numeric(mean, errors="coerce")
    sd = pd.to_numeric(sd, errors="coerce")
    return mean / sd.replace(0, np.nan)


def build_harmonized_stdmean(df, scale_pairs, label):
    out = pd.Series(np.nan, index=df.index)
    used_scale = pd.Series("", index=df.index)

    missing_sd_log = []

    for mean_col, sd_col in scale_pairs:
        if mean_col not in df.columns or sd_col not in df.columns:
            continue

        std = standardized_mean(df[mean_col], df[sd_col])

        missing_sd = std.isna() & df[mean_col].notna() & df[sd_col].isna()
        if missing_sd.any():
            missing_sd_log.append(
                f"{label}: {mean_col} missing SD in {missing_sd.sum()} studies"
            )

        mask = out.isna() & std.notna()
        out.loc[mask] = std.loc[mask]
        used_scale.loc[mask] = mean_col

    return out, used_scale, missing_sd_log


def identify_yeo_columns(df, id_col, clinical_cols):
    cols = list(df.columns)
    id_idx = cols.index(id_col)
    clin_idxs = [cols.index(c) for c in clinical_cols if c in cols]
    stop = min(clin_idxs) if clin_idxs else len(cols)

    brain_cols = cols[id_idx + 1 : stop]

    target = set(TARGET_REGIONS)
    return [c for c in brain_cols if c in target]


def run_meta_reg(df, yeo_cols, predictor, weights):
    rows = []

    for col in yeo_cols:
        y = pd.to_numeric(df[col], errors="coerce")
        x = df[predictor]

        m = y.notna() & x.notna() & (weights > 0)
        if m.sum() < MIN_N:
            continue

        X = sm.add_constant(x[m].astype(float))
        Y = y[m].astype(float)
        W = weights[m].astype(float)

        res = sm.WLS(Y, X, weights=W).fit(cov_type="HC3")

        coef_name = X.columns[1]
        rows.append({
            "network": col,
            "predictor": predictor,
            "beta": float(res.params.loc[coef_name]),
            "p": float(res.pvalues.loc[coef_name]),
            "n": int(m.sum())
        })

    return pd.DataFrame(rows)


def run_all(df, yeo_cols, weights, outdir):
    all_results = []

    for predictor in [
        "depression_severity_std",
        "mania_severity_std",
        "psychosis_severity_std",
    ]:
        res = run_meta_reg(df, yeo_cols, predictor, weights)
        if res.empty:
            continue

        res["q"] = fdrcorrection(res["p"])[1]
        res.to_csv(outdir / f"meta_reg_{predictor}_yeo.csv", index=False)
        all_results.append(res)

    if all_results:
        pd.concat(all_results).to_csv(
            outdir / "meta_reg_all_severity_yeo.csv",
            index=False
        )


def main(args):
    df = pd.read_csv(args.input)

    # temporary fix: coerce PANSS median/IQR text to numeric mean/SD
    if "PANSS_positive" in df.columns:
        df["PANSS_positive"] = df["PANSS_positive"].replace(
            {"8 (median)": 8}
        )
    if "PANSS_positive_sd" in df.columns:
        df["PANSS_positive_sd"] = df["PANSS_positive_sd"].replace(
            {"4 (IQR)": 4}
        )

    # restrict to main analysis rows
    if "main_analysis" in df.columns:
        df = df[df["main_analysis"] == 1].copy()

    # weights
    if "n_patients" in df.columns:
        weights = pd.to_numeric(df["n_patients"], errors="coerce").fillna(1.0)
        weights = weights.loc[df.index]
    else:
        weights = pd.Series(1.0, index=df.index)

    # build harmonized standardized means
    dep, dep_scale, dep_sd_log = build_harmonized_stdmean(
        df, DEPRESSION_SCALES_PRIORITY, "Depression"
    )
    man, man_scale, man_sd_log = build_harmonized_stdmean(
        df, MANIA_SCALES_PRIORITY, "Mania"
    )
    psy, psy_scale, psy_sd_log = build_harmonized_stdmean(
        df, PSYCHOSIS_SCALES_PRIORITY, "Psychosis"
    )

    df["depression_severity_std"] = dep
    df["mania_severity_std"] = man
    df["psychosis_severity_std"] = psy

    # report SD issues
    if dep_sd_log or man_sd_log or psy_sd_log:
        print("\n[WARN] Missing SDs detected:")
        for msg in dep_sd_log + man_sd_log + psy_sd_log:
            print("  -", msg)

    # identify Yeo columns
    clinical_cols = [
        "n_patients", "age_patients", "male_n_patients",
        "dominate_bd_type_1_other", "dominate_bd_type_1_2_combined",
        "mood_state_recruited", "predominate_mood", "psychosis_recruited",
        "perc_depressed", "perc_euthymic", "perc_mania", "perc_mixed",
        "illness_duration_years", "age_onset_years",
        "BMI", "on_medication_perc", "lithium_perc",
        "depression_severity_std", "mania_severity_std",
        "psychosis_severity_std",
    ]

    yeo_cols = identify_yeo_columns(df, args.id_col, clinical_cols)
    print(f"[INFO] Running meta-regression on {len(yeo_cols)} Yeo networks")

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    run_all(df, yeo_cols, weights, outdir)

    # sensitivity: exclude predominate_mood == 2
    if "predominate_mood" in df.columns:
        df_sens = df[df["predominate_mood"] != 2].copy()
        weights_sens = weights.loc[df_sens.index]
        outdir_sens = outdir / "sensitivity_exclude_predominate_mood_2"
        outdir_sens.mkdir(parents=True, exist_ok=True)
        run_all(df_sens, yeo_cols, weights_sens, outdir_sens)

    # sensitivity: depression in predominate_mood == 1 or 4, mania in predominate_mood == 3
    if "predominate_mood" in df.columns:
        df_dep = df[df["predominate_mood"].isin([1, 4])].copy()
        weights_dep = weights.loc[df_dep.index]
        outdir_dep = outdir / "sensitivity_predominate_mood_1_4_depression"
        outdir_dep.mkdir(parents=True, exist_ok=True)
        res_dep = run_meta_reg(df_dep, yeo_cols, "depression_severity_std", weights_dep)
        if not res_dep.empty:
            res_dep["q"] = fdrcorrection(res_dep["p"])[1]
            res_dep.to_csv(outdir_dep / "meta_reg_depression_severity_std_yeo.csv", index=False)

        df_man = df[df["predominate_mood"] == 3].copy()
        weights_man = weights.loc[df_man.index]
        outdir_man = outdir / "sensitivity_predominate_mood_3_mania"
        outdir_man.mkdir(parents=True, exist_ok=True)
        res_man = run_meta_reg(df_man, yeo_cols, "mania_severity_std", weights_man)
        if not res_man.empty:
            res_man["q"] = fdrcorrection(res_man["p"])[1]
            res_man.to_csv(outdir_man / "meta_reg_mania_severity_std_yeo.csv", index=False)

    # sensitivity: dominate_bd_type_1_2_combined == 1, 2, 3
    if "dominate_bd_type_1_2_combined" in df.columns:
        for val in [1, 2, 3]:
            df_bd = df[df["dominate_bd_type_1_2_combined"] == val].copy()
            weights_bd = weights.loc[df_bd.index]
            outdir_bd = outdir / f"sensitivity_dominate_bd_type_1_2_combined_{val}"
            outdir_bd.mkdir(parents=True, exist_ok=True)
            run_all(df_bd, yeo_cols, weights_bd, outdir_bd)

    print("\n[OK] Severity meta-regression (within-study standardized means) complete.")
    print("Predictors:")
    print("  - depression_severity_std")
    print("  - mania_severity_std")
    print("  - psychosis_severity_std")
    print(f"Results written to: {outdir}")
    if "predominate_mood" in df.columns:
        print("Sensitivity results written to:")
        print(f"  - {outdir / 'sensitivity_exclude_predominate_mood_2'}")
        print(f"  - {outdir / 'sensitivity_predominate_mood_1_4_depression'}")
        print(f"  - {outdir / 'sensitivity_predominate_mood_3_mania'}")
    if "dominate_bd_type_1_2_combined" in df.columns:
        print(f"  - {outdir / 'sensitivity_dominate_bd_type_1_2_combined_1'}")
        print(f"  - {outdir / 'sensitivity_dominate_bd_type_1_2_combined_2'}")
        print(f"  - {outdir / 'sensitivity_dominate_bd_type_1_2_combined_3'}")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--input", required=True, help="Merged study-level CSV")
    p.add_argument("--outdir", default="severity_meta_reg_yeo")
    p.add_argument("--id-col", default="study_id")
    args = p.parse_args()

    main(args)
