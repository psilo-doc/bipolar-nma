#!/usr/bin/env python3
"""
CBNM (Coordinate-Based Network Mapping) Meta-Analysis Pipeline
Hybrid strategy:
- Parcel-level (regions): overall characterization
- Network-level (Yeo + subcorticals): main inferential space

Row-inclusion rules (hard-coded flags in the input CSV):
- ALL "main/overall" analyses use rows where main_analysis == 1
  (pooled region, pooled network, meta-regression, LOSO, and non-subtype subgroups like mood state/age)
- ALL BD-subtype comparisons/analyses use rows where subtype_analysis == 1
  (e.g., BD1 vs BD2 / BD subtype pooled + contrasts)

IMPORTANT:
- main_analysis and subtype_analysis are INDEPENDENT flags.
- Rows may have BOTH flags == 1; this is allowed.
"""

import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import fdrcorrection
from multiprocessing import Pool, cpu_count

# ============================================================
# ======================== HELPERS ============================
# ============================================================

def summarize_dataset(df: pd.DataFrame, outdir: Path) -> None:
    required = ["study_id", "dominate_bd_type_1_2_combined"]
    missing = [col for col in required if col not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns: {', '.join(missing)}")

    subtype_pairs = df[["study_id", "dominate_bd_type_1_2_combined"]].drop_duplicates()
    subtype_counts = subtype_pairs.groupby("study_id")["dominate_bd_type_1_2_combined"].nunique()

    metrics = {
        "n_studies": df["study_id"].nunique(),
        "n_samples": df["study_id"].nunique(),
        "n_foci": len(df),
        "n_samples_with_multiple_subtypes": int((subtype_counts > 1).sum()),
    }

    outdir.mkdir(parents=True, exist_ok=True)
    out_path = outdir / "dataset_counts.csv"
    pd.DataFrame(
        {"metric": list(metrics.keys()), "value": list(metrics.values())}
    ).to_csv(out_path, index=False)
    print(f"Wrote dataset_counts.csv to {out_path}")

def identify_brain_columns_by_prefix(
    df,
    id_col,
    extra_brain_cols=None,
    allowed_prefixes=(
        "L_Visual", "L_Somatomotor", "L_DorsalAttention", "L_VentralAttention",
        "L_Limbic", "L_Control", "L_Default",
        "R_Visual", "R_Somatomotor", "R_DorsalAttention", "R_VentralAttention",
        "R_Limbic", "R_Control", "R_Default",
        "L_Region", "R_Region",  # Glasser parcels
        "lh.", "rh.",
    ),
):
    exclude = {
        id_col,
        "study_id",
        "main_analysis",
        "subtype_analysis",
        "coordinate_study",
        "dataset",
        "paper",
        "author",
        "year",
    }
    extra = set(extra_brain_cols or [])
    brain_cols = []
    for col in df.columns:
        if col in exclude:
            continue
        if col in extra or col.startswith(allowed_prefixes):
            brain_cols.append(col)
    return brain_cols


def fdr_series(pvals):
    s = pd.Series(pvals, dtype=float)
    mask = s.notna().values
    q = np.full_like(s, np.nan, dtype=float)
    if mask.sum() > 0:
        _, q_masked = fdrcorrection(s.values[mask])
        q[mask] = q_masked
    return q


def wmean(x, w):
    if np.sum(w) == 0:
        return np.nan
    return float(np.sum(w * x) / np.sum(w))


def bootstrap_ci_weighted(x, w, n_boot=5000, alpha=0.05, seed=7):
    rng = np.random.default_rng(seed)
    x = np.asarray(x, float)
    w = np.asarray(w, float)

    m = np.isfinite(x) & np.isfinite(w) & (w > 0)
    x = x[m]; w = w[m]
    if len(x) == 0:
        return np.nan, np.nan

    draws = rng.integers(0, len(x), size=(n_boot, len(x)))
    x_s = x[draws]
    w_s = w[draws]

    wsum = w_s.sum(axis=1)
    means = np.where(wsum > 0, (w_s * x_s).sum(axis=1) / wsum, np.nan)

    lo, hi = np.nanquantile(means, [alpha / 2, 1 - alpha / 2])
    return float(lo), float(hi)


def safe_log1p(x):
    x = pd.to_numeric(x, errors="coerce")
    return np.log1p(np.maximum(x, 0))


# ============================================================
# ================= PUBLICATION BIAS TESTS ===================
# ============================================================

def eggers_test(effect_sizes, standard_errors):
    """
    Egger's regression test for funnel plot asymmetry.

    Regresses standardized effect sizes (effect/SE) on precision (1/SE).
    Significant intercept indicates asymmetry (potential publication bias).

    Returns:
        dict with intercept, intercept_se, intercept_p, slope, n
    """
    es = np.asarray(effect_sizes, dtype=float)
    se = np.asarray(standard_errors, dtype=float)

    # Filter valid values
    mask = np.isfinite(es) & np.isfinite(se) & (se > 0)
    es = es[mask]
    se = se[mask]

    if len(es) < 10:  # Need sufficient studies for meaningful test
        return {
            "intercept": np.nan,
            "intercept_se": np.nan,
            "intercept_p": np.nan,
            "slope": np.nan,
            "n": len(es),
            "test_performed": False
        }

    # Standardized effect size (z-score)
    z = es / se
    # Precision
    precision = 1.0 / se

    # Egger's regression: z ~ intercept + slope * precision
    X = sm.add_constant(precision)
    model = sm.OLS(z, X).fit()

    return {
        "intercept": float(model.params[0]),
        "intercept_se": float(model.bse[0]),
        "intercept_p": float(model.pvalues[0]),
        "slope": float(model.params[1]),
        "n": len(es),
        "test_performed": True
    }


def compute_funnel_data(effect_sizes, standard_errors, study_ids=None):
    """
    Compute data for funnel plot visualization.

    Returns DataFrame with:
        - effect_size: observed effect
        - se: standard error
        - precision: 1/SE
        - study_id: optional identifier
    """
    es = np.asarray(effect_sizes, dtype=float)
    se = np.asarray(standard_errors, dtype=float)

    mask = np.isfinite(es) & np.isfinite(se) & (se > 0)

    data = {
        "effect_size": es[mask],
        "se": se[mask],
        "precision": 1.0 / se[mask],
    }

    if study_ids is not None:
        ids = np.asarray(study_ids)
        data["study_id"] = ids[mask]

    return pd.DataFrame(data)


def run_publication_bias_analysis(df, network_cols, weights, outdir):
    """
    Run publication bias analyses for Yeo network columns.

    For each network:
    1. Compute pseudo-SE from sample size (SE ~ 1/sqrt(n))
    2. Run Egger's test
    3. Generate funnel plot data

    Args:
        df: DataFrame with network z-scores
        network_cols: list of combined Yeo network column names
        weights: sample sizes (n_patients)
        outdir: output directory

    Returns:
        DataFrame with Egger's test results per network
    """
    egger_rows = []
    all_funnel_data = []

    for col in network_cols:
        es = pd.to_numeric(df[col], errors="coerce").values
        n = weights.values

        # Compute pseudo-SE: SE ~ 1/sqrt(n) for standardized effects
        # This is an approximation; true SE would require within-study variance
        se = 1.0 / np.sqrt(np.maximum(n, 1))

        # Valid mask
        mask = np.isfinite(es) & np.isfinite(se) & (se > 0) & (n > 0)

        if mask.sum() < 10:
            egger_rows.append({
                "network": col,
                "egger_intercept": np.nan,
                "egger_intercept_se": np.nan,
                "egger_p": np.nan,
                "egger_slope": np.nan,
                "n_studies": int(mask.sum()),
                "interpretation": "Insufficient studies (n<10)"
            })
            continue

        # Run Egger's test
        result = eggers_test(es[mask], se[mask])

        # Interpretation
        if result["test_performed"]:
            if result["intercept_p"] < 0.05:
                if result["intercept"] > 0:
                    interp = "Significant asymmetry (small-study effects favoring larger effects)"
                else:
                    interp = "Significant asymmetry (small-study effects favoring smaller effects)"
            else:
                interp = "No significant asymmetry detected"
        else:
            interp = "Test not performed"

        egger_rows.append({
            "network": col,
            "egger_intercept": result["intercept"],
            "egger_intercept_se": result["intercept_se"],
            "egger_p": result["intercept_p"],
            "egger_slope": result["slope"],
            "n_studies": result["n"],
            "interpretation": interp
        })

        # Funnel plot data
        study_ids = df["study_id"].values if "study_id" in df.columns else None
        funnel_df = compute_funnel_data(es[mask], se[mask],
                                        study_ids[mask] if study_ids is not None else None)
        funnel_df["network"] = col
        all_funnel_data.append(funnel_df)

    # Save results
    egger_df = pd.DataFrame(egger_rows)
    egger_df.to_csv(outdir / "publication_bias_eggers_test.csv", index=False)

    if all_funnel_data:
        funnel_combined = pd.concat(all_funnel_data, ignore_index=True)
        funnel_combined.to_csv(outdir / "publication_bias_funnel_data.csv", index=False)

    # Print summary
    print("\n[INFO] Publication Bias Analysis (Egger's Test):")
    print("-" * 70)
    for _, row in egger_df.iterrows():
        p_str = f"p={row['egger_p']:.4f}" if pd.notna(row['egger_p']) else "p=NA"
        print(f"  {row['network']:<20} | intercept={row['egger_intercept']:>7.3f} | {p_str} | {row['interpretation']}")
    print("-" * 70)

    return egger_df


def add_combined_lr_pairs(df, names):
    combined_cols = []
    missing = []
    for name in names:
        l = f"L_{name}"
        r = f"R_{name}"
        cols = [c for c in (l, r) if c in df.columns]
        if not cols:
            missing.append(name)
            continue
        df[name] = df[cols].mean(axis=1, skipna=True)
        combined_cols.append(name)
    return combined_cols, missing


# ============================================================
# ===================== META-REG WORKER =======================
# ============================================================

# IMPORTANT: controls whether predictors are treated as continuous vs categorical
# Predictors not listed here are modeled as categorical via C(...), even when
# coded numerically (e.g., 0/1 or 1/2/3/4) by design.
META_CONTINUOUS = [
    "n_patients",
    "age_patients",
    "pct_male",
    "illness_duration_years",
    "age_onset_years",
    "lithium_perc",
    "antipsychotic_perc",
    "antidepressant_perc",
    "nos_total",
]


def meta_worker(args):
    pred, col, df, weights = args
    y = safe_log1p(df[col])

    d = pd.DataFrame({"y": y, pred: df[pred], "w": weights}).dropna()

    # small sample guard
    if len(d) < 8:
        return []

    # if categorical with <=1 level in the available data, skip
    if pred not in META_CONTINUOUS and d[pred].nunique() <= 1:
        return []

    term = pred if pred in META_CONTINUOUS else f"C({pred})"
    formula = f"y ~ {term}"

    try:
        res = smf.wls(formula=formula, data=d, weights=d["w"]).fit(cov_type="HC3")
    except Exception:
        return []

    out = []
    for name, beta, pval in zip(res.params.index, res.params.values, res.pvalues.values):
        if name == "Intercept":
            continue
        out.append({
            "region": col,
            "predictor": pred,
            "term": name,
            "beta": float(beta),
            "p": float(pval),
            "n": int(len(d))
        })
    return out


# ============================================================
# ===================== OVERALL POOLED ========================
# ============================================================

def _pooled_overall_worker(args):
    col, df, weights = args
    x = pd.to_numeric(df[col], errors="coerce")
    m = x.notna() & (weights > 0)
    x = x[m].to_numpy(float)
    w = weights[m].to_numpy(float)

    if len(x) == 0:
        return None

    mean_w = wmean(x, w)
    lo, hi = bootstrap_ci_weighted(x, w)
    n = len(x)
    n_conv = int((np.abs(x) >= 3).sum())

    return {
        "region": col,
        "n_all": n,
        "n_conv": n_conv,
        "n_conv_over_n_all": f"{n_conv}/{n}",
        "mean_abs_z": mean_w,
        "ci_lo": lo,
        "ci_hi": hi,
    }


def pooled_overall(df, cols, weights, outdir, name, top_k=15):
    tasks = [(c, df, weights) for c in cols]

    with Pool(cpu_count()) as pool:
        rows = [r for r in pool.map(_pooled_overall_worker, tasks) if r is not None]

    out = pd.DataFrame(rows)
    if out.empty:
        return out

    out = out.sort_values("mean_abs_z", ascending=False)
    out.to_csv(outdir / f"{name}.csv", index=False)

    if top_k is not None:
        out.head(top_k).to_csv(outdir / f"top{top_k}_{name}.csv", index=False)

    return out


# ============================================================
# =================== SUBGROUP POOLED =========================
# ============================================================

def pooled_by_group(df, cols, weights, name, series, out_rows, min_n=5):
    levels = sorted(pd.Series(series).dropna().unique().tolist())
    if not levels:
        return

    for lv in levels:
        mask = (series == lv)
        for col in cols:
            x = pd.to_numeric(df[col], errors="coerce")
            m = mask & x.notna() & (weights > 0)
            if m.sum() < min_n:
                continue

            xv = x[m].to_numpy(float)
            wv = weights[m].to_numpy(float)

            mean_w = wmean(xv, wv)
            lo, hi = bootstrap_ci_weighted(xv, wv)
            nconv = int((np.abs(xv) >= 3).sum())

            out_rows.append({
                "subgroup": name,
                "level": str(lv),
                "region": col,
                "n_all": len(xv),
                "mean_abs_z": mean_w,
                "ci_lo": lo,
                "ci_hi": hi,
                "n_conv": nconv,
                "n_conv_over_n_all": f"{nconv}/{len(xv)}"
            })


# ============================================================
# ======================== CONTRASTS ==========================
# ============================================================

def run_binary_contrast(df, cols, weights, name, series, out_rows, min_n=6):
    g = pd.to_numeric(series, errors="coerce")
    levels = sorted(pd.Series(g).dropna().unique().tolist())
    if len(levels) != 2:
        return

    mapping = {levels[0]: 0.0, levels[1]: 1.0}
    g = g.map(mapping)
    label = f"{name}_{levels[1]}-vs-{levels[0]}"

    for col in cols:
        x = pd.to_numeric(df[col], errors="coerce")
        m = x.notna() & g.notna() & (weights > 0)
        if m.sum() < min_n:
            continue

        y = x[m].astype(float)
        X = sm.add_constant(g[m].astype(float))
        w = weights[m].astype(float)
        res = sm.WLS(y, X, weights=w).fit()

        out_rows.append({
            "contrast": label,
            "region": col,
            "beta": float(res.params.iloc[1]),
            "p": float(res.pvalues.iloc[1]),
            "n": int(m.sum())
        })


def run_binary_contrast_fixed(df, cols, weights, label, series, mapping, out_rows, min_n=6):
    g = pd.to_numeric(series, errors="coerce").map(mapping)

    for col in cols:
        x = pd.to_numeric(df[col], errors="coerce")
        m = x.notna() & g.notna() & (weights > 0)
        if m.sum() < min_n:
            continue

        y = x[m].astype(float)
        X = sm.add_constant(g[m].astype(float))
        w = weights[m].astype(float)
        res = sm.WLS(y, X, weights=w).fit()

        out_rows.append({
            "contrast": label,
            "region": col,
            "beta": float(res.params.iloc[1]),
            "p": float(res.pvalues.iloc[1]),
            "n": int(m.sum())
        })


def run_multilevel_pairwise(df, cols, weights, name, series, out_rows, min_n=6):
    g = series.copy()
    cats = sorted(pd.Series(g).dropna().unique().tolist())
    if len(cats) < 2:
        return

    for i in range(len(cats)):
        for j in range(i + 1, len(cats)):
            gi, gj = cats[i], cats[j]
            mask = g.isin([gi, gj])
            if mask.sum() < min_n:
                continue
            mapping = {gi: 0.0, gj: 1.0}
            g_pair = g.map(mapping)

            for col in cols:
                x = pd.to_numeric(df[col], errors="coerce")
                m = mask & x.notna() & (weights > 0)
                if m.sum() < min_n:
                    continue

                subtype_series = None
                if "_BDTypeGroup123" in df.columns:
                    subtype_series = df.loc[m, "_BDTypeGroup123"]
                n_total = int(m.sum())
                n_bd1 = int((subtype_series == "BD1").sum()) if subtype_series is not None else np.nan
                n_bd2 = int((subtype_series == "BD2").sum()) if subtype_series is not None else np.nan

                y = x[m].astype(float)
                X = sm.add_constant(g_pair[m].astype(float))
                w = weights[m].astype(float)
                res = sm.WLS(y, X, weights=w).fit()

                out_rows.append({
                    "contrast": f"{name}_{gj}-vs-{gi}",
                    "region": col,
                    "beta": float(res.params.iloc[1]),
                    "p": float(res.pvalues.iloc[1]),
                    "n": n_total,
                    "n_total": n_total,
                    "n_bd1": n_bd1,
                    "n_bd2": n_bd2
                })

def run_euthymia_vs_rest(df, cols, weights, out_rows, min_n=6):
    """
    Sensitivity analysis (MAIN ONLY):
    Predominant euthymia (predominate_mood == 2) vs all other studies.
    """
    g = pd.to_numeric(df["predominate_mood"], errors="coerce")
    g = g.map({2: 1}).fillna(0)  # 1 = euthymic, 0 = all others

    for col in cols:
        x = pd.to_numeric(df[col], errors="coerce")
        m = x.notna() & (weights > 0)

        if m.sum() < min_n:
            continue

        y = x[m].astype(float)
        X = sm.add_constant(g[m].astype(float))
        w = weights[m].astype(float)

        res = sm.WLS(y, X, weights=w).fit()

        out_rows.append({
            "contrast": "PredEuthymic_vs_AllOthers",
            "region": col,
            "beta": float(res.params.iloc[1]),
            "p": float(res.pvalues.iloc[1]),
            "n": int(m.sum())
        })


def run_euthymia_vs_rest_excluding_unclear(df, cols, weights, out_rows, min_n=6):
    """
    Sensitivity analysis (MAIN ONLY):
    Predominant euthymia (predominate_mood == 2) vs all other studies,
    excluding unclear mood states (predominate_mood == 4).
    """
    g_raw = pd.to_numeric(df["predominate_mood"], errors="coerce")
    g = pd.Series(0.0, index=g_raw.index)
    g[g_raw == 2] = 1.0
    g[g_raw == 4] = np.nan

    for col in cols:
        x = pd.to_numeric(df[col], errors="coerce")
        m = x.notna() & (weights > 0) & g.notna()

        if m.sum() < min_n:
            continue

        y = x[m].astype(float)
        X = sm.add_constant(g[m].astype(float))
        w = weights[m].astype(float)

        res = sm.WLS(y, X, weights=w).fit()

        out_rows.append({
            "contrast": "PredEuthymic_vs_AllOthers_ExclUnclear",
            "region": col,
            "beta": float(res.params.iloc[1]),
            "p": float(res.pvalues.iloc[1]),
            "n": int(m.sum())
        })


# ============================================================
# ============= NOS-ADJUSTED SENSITIVITY HELPERS ==============
# ============================================================

def _nos_adjusted_pooled_worker(args):
    """Pooled mean after partialing out nos_total via WLS.

    Fits  y ~ nos_total  (weighted), then reports the predicted value at
    the sample-mean NOS (i.e. the adjusted intercept) with bootstrap CI.
    """
    col, df, weights, nos = args
    y = pd.to_numeric(df[col], errors="coerce")
    m = y.notna() & (weights > 0) & nos.notna()
    if m.sum() < 8:
        return None

    yv = y[m].astype(float)
    nv = nos[m].astype(float)
    wv = weights[m].astype(float)

    # Centre NOS so the intercept = adjusted mean at mean(NOS)
    nos_c = nv - nv.mean()
    X = sm.add_constant(nos_c)
    try:
        res = sm.WLS(yv, X, weights=wv).fit()
    except Exception:
        return None

    adj_mean = float(res.params.iloc[0])  # intercept = mean at average NOS

    # Bootstrap CI on residuals + intercept
    resid = yv.values - res.predict(X).values + adj_mean
    lo, hi = bootstrap_ci_weighted(resid, wv.values)
    n = int(m.sum())
    n_conv = int((np.abs(yv.values) >= 3).sum())

    return {
        "region": col,
        "n_all": n,
        "n_conv": n_conv,
        "n_conv_over_n_all": f"{n_conv}/{n}",
        "mean_abs_z_nos_adj": adj_mean,
        "ci_lo": lo,
        "ci_hi": hi,
    }


def pooled_overall_nos_adjusted(df, cols, weights, nos, outdir, name, top_k=15):
    tasks = [(c, df, weights, nos) for c in cols]
    with Pool(cpu_count()) as pool:
        rows = [r for r in pool.map(_nos_adjusted_pooled_worker, tasks) if r is not None]
    out = pd.DataFrame(rows)
    if out.empty:
        return out
    out = out.sort_values("mean_abs_z_nos_adj", ascending=False)
    out.to_csv(outdir / f"{name}.csv", index=False)
    if top_k is not None:
        out.head(top_k).to_csv(outdir / f"top{top_k}_{name}.csv", index=False)
    return out


def run_binary_contrast_nos_adjusted(df, cols, weights, name, series, nos, out_rows, min_n=6):
    """Binary contrast controlling for nos_total."""
    g = pd.to_numeric(series, errors="coerce")
    levels = sorted(pd.Series(g).dropna().unique().tolist())
    if len(levels) != 2:
        return
    mapping = {levels[0]: 0.0, levels[1]: 1.0}
    g = g.map(mapping)
    label = f"{name}"

    for col in cols:
        x = pd.to_numeric(df[col], errors="coerce")
        m = x.notna() & g.notna() & (weights > 0) & nos.notna()
        if m.sum() < min_n:
            continue
        d = pd.DataFrame({"y": x[m].astype(float), "g": g[m].astype(float),
                          "nos": nos[m].astype(float), "w": weights[m].astype(float)})
        try:
            res = smf.wls("y ~ g + nos", data=d, weights=d["w"]).fit(cov_type="HC3")
        except Exception:
            continue
        out_rows.append({
            "contrast": label,
            "region": col,
            "beta": float(res.params["g"]),
            "p": float(res.pvalues["g"]),
            "nos_beta": float(res.params["nos"]),
            "nos_p": float(res.pvalues["nos"]),
            "n": int(m.sum())
        })


def run_multilevel_pairwise_nos_adjusted(df, cols, weights, name, series, nos, out_rows, min_n=6):
    """Pairwise contrasts controlling for nos_total."""
    g = series.copy()
    cats = sorted(pd.Series(g).dropna().unique().tolist())
    if len(cats) < 2:
        return
    for i in range(len(cats)):
        for j in range(i + 1, len(cats)):
            gi, gj = cats[i], cats[j]
            mask = g.isin([gi, gj])
            if mask.sum() < min_n:
                continue
            g_pair = g.map({gi: 0.0, gj: 1.0})
            for col in cols:
                x = pd.to_numeric(df[col], errors="coerce")
                m = mask & x.notna() & (weights > 0) & nos.notna()
                if m.sum() < min_n:
                    continue
                d = pd.DataFrame({"y": x[m].astype(float), "g": g_pair[m].astype(float),
                                  "nos": nos[m].astype(float), "w": weights[m].astype(float)})
                try:
                    res = smf.wls("y ~ g + nos", data=d, weights=d["w"]).fit(cov_type="HC3")
                except Exception:
                    continue
                out_rows.append({
                    "contrast": f"{name}_{gj}-vs-{gi}",
                    "region": col,
                    "beta": float(res.params["g"]),
                    "p": float(res.pvalues["g"]),
                    "nos_beta": float(res.params["nos"]),
                    "nos_p": float(res.pvalues["nos"]),
                    "n": int(m.sum())
                })


# ======================== MAIN FUNCTION ========================

def main(args):
    in_path = Path(args.input)
    out_dir = Path(args.outdir)
    out_dir.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(in_path)
    summarize_dataset(df, out_dir)
    id_col = args.id_col
    df[id_col] = df[id_col].astype(str)

    yeo_networks = [
        "Visual",
        "Somatomotor",
        "DorsalAttention",
        "VentralAttention",
        "Limbic",
        "Control",
        "Default",
    ]

    combined_yeo_cols, missing_yeo = add_combined_lr_pairs(df, yeo_networks)
    if missing_yeo:
        print("[WARN] Missing Yeo network columns (both L/R absent): " + ", ".join(missing_yeo))

    subcorticals = ["Thalamus", "Caudate", "Putamen", "Pallidum", "Hippocampus", "Amygdala"]
    combined_subcorticals, missing_subcortical = add_combined_lr_pairs(df, subcorticals)
    if missing_subcortical:
        print("[WARN] Missing subcortical columns (both L/R absent): " + ", ".join(missing_subcortical))

    # ----------------------------------------------------------
    # row-inclusion controlled by independent flags
    #   - main analyses: main_analysis == 1
    #   - BD subtype analyses: subtype_analysis == 1
    # Overlap is allowed.
    # ----------------------------------------------------------
    for col in ["main_analysis", "subtype_analysis"]:
        if col not in df.columns:
            raise ValueError(f"Missing required column '{col}' in input CSV.")

    main_mask = pd.to_numeric(df["main_analysis"], errors="coerce").fillna(0).astype(int).eq(1)
    subtype_mask = pd.to_numeric(df["subtype_analysis"], errors="coerce").fillna(0).astype(int).eq(1)

    df_main = df[main_mask].copy()
    df_subtype = df[subtype_mask].copy()

    yeo_prefixes = [
        "L_Visual", "L_Somatomotor", "L_DorsalAttention", "L_VentralAttention",
        "L_Limbic", "L_Control", "L_Default",
        "R_Visual", "R_Somatomotor", "R_DorsalAttention", "R_VentralAttention",
        "R_Limbic", "R_Control", "R_Default",
    ]

    subcorticals_lr = [
        "L_Thalamus", "L_Caudate", "L_Putamen", "L_Pallidum", "L_Hippocampus", "L_Amygdala",
        "R_Thalamus", "R_Caudate", "R_Putamen", "R_Pallidum", "R_Hippocampus", "R_Amygdala",
    ]

    # Identify brain columns using MAIN df (the one used for overall inference)
    brain_cols_all = identify_brain_columns_by_prefix(
        df_main,
        id_col,
        extra_brain_cols=subcorticals_lr,
        allowed_prefixes=tuple(yeo_prefixes) + ("L_Region", "R_Region", "lh.", "rh."),
    )
    non_brain_cols = {
        "main_analysis",
        "subtype_analysis",
        "coordinate_study",
        "study_id",
        "dataset",
        "paper",
        "author",
        "year",
        "n_patients",
        "age_patients",
        "male_n_patients",
        "pct_male",
        "dominate_bd_type_1_2_combined",
        "dominate_bd_type_1_other",
        "perc_bd_1",
        "perc_bd_2",
        "mood_state_recruited",
        "predominate_mood",
        "psychosis_recruited",
        "perc_depressed",
        "perc_euthymic",
        "perc_mania",
        "perc_mixed",
        "perc_psychosis_current_past",
        "illness_duration_years",
        "age_onset_years",
        "depression_episodes_past",
        "mania_hypo_episodes_past",
        "past_episodes_any",
        "BMI",
        "comorbidity_excluded",
        "on_medication_perc",
        "lithium_perc",
        "antipsychotic_perc",
        "antidepressant_perc",
        "nos_total",
    }
    if id_col:
        non_brain_cols.add(id_col)
    detected_forbidden = sorted(
        set(brain_cols_all).intersection(non_brain_cols)
    )
    if detected_forbidden:
        print(
            "[WARN] Non-brain columns matched brain prefixes and were removed: "
            + ", ".join(detected_forbidden)
        )
    brain_cols_all = [c for c in brain_cols_all if c not in non_brain_cols]
    print(f"[INFO] Total brain columns detected: {len(brain_cols_all)}")
    print(f"[INFO] Total brain columns (first 20): {brain_cols_all[:20]}")
    if not brain_cols_all:
        print("[WARN] No brain columns detected by prefix. Check input column names.")

    # Weights on full df, then subset to match whichever df is used
    if "n_patients" in df.columns:
        weights_all = pd.to_numeric(df["n_patients"], errors="coerce").fillna(0.0)
    else:
        weights_all = pd.Series(1.0, index=df.index)

    weights_main = weights_all.loc[df_main.index]
    weights_subtype = weights_all.loc[df_subtype.index]

    # ----------------- DEFINE NETWORK vs REGION COLUMNS -----------------

    present_subcorticals = [c for c in combined_subcorticals if c in df_main.columns]
    network_cols = combined_yeo_cols + present_subcorticals
    print(f"[INFO] Network-space columns detected: {len(network_cols)}")
    print(f"[INFO] Network-space columns (first 20): {network_cols[:20]}")
    if not network_cols:
        print("[WARN] No network columns detected. Check input column names.")

    network_lr_cols = [c for c in yeo_prefixes + subcorticals_lr if c in df_main.columns]
    region_cols = [
        c for c in brain_cols_all
        if c not in network_lr_cols
        and c not in combined_yeo_cols
        and c not in combined_subcorticals
    ]

    # ----------------- DERIVED CLINICAL VARIABLES -----------------

    # pct male
    if {"male_n_patients", "n_patients"}.issubset(df.columns):
        df["pct_male"] = (
            pd.to_numeric(df["male_n_patients"], errors="coerce")
            / pd.to_numeric(df["n_patients"], errors="coerce") * 100.0
        )
    else:
        df["pct_male"] = np.nan

    # Age: >=40 vs <40
    if "age_patients" in df.columns:
        ages = pd.to_numeric(df["age_patients"], errors="coerce")
        # 18 Nov 2026: a missing mean age is left unassigned (previously NaN fell into ">=40" / "<40")
        df["_Age40Group"] = pd.Series(np.where(ages >= 40, ">=40", np.where(ages < 40, "<40", None)), index=df.index, dtype=object)
        df["_Age3Group"] = pd.Series(np.where(ages <= 20, "0-20", np.where(ages < 40, "21-40", np.where(ages >= 40, ">=40", None))), index=df.index, dtype=object)
    else:
        df["_Age40Group"] = np.nan
        df["_Age3Group"] = np.nan

    # BD types
    if "dominate_bd_type_1_2_combined" in df.columns:
        df["_BDTypeGroup123"] = (
            pd.to_numeric(df["dominate_bd_type_1_2_combined"], errors="coerce")
            .map({1: "BD1", 2: "BD2", 3: "Combined"})
        )

    if "dominate_bd_type_1_other" in df.columns:
        df["_BDTypeGroupOther"] = (
            pd.to_numeric(df["dominate_bd_type_1_other"], errors="coerce")
            .map({1: "BD1", 2: "Other"})
        )

    # Mood state recruited
    if "mood_state_recruited" in df.columns:
        df["_MoodStateGroup"] = (
            pd.to_numeric(df["mood_state_recruited"], errors="coerce")
            .map({
                1: "Depressed",
                2: "Euthymic",
                3: "Mania/Hypomania",
                4: "NR/Combined",
            })
        )

    # Predominant Mood
    if "predominate_mood" in df.columns:
        df["_PredMoodGroup"] = (
            pd.to_numeric(df["predominate_mood"], errors="coerce")
            .map({
                1: "PredDepressed",
                2: "PredEuthymic",
                3: "PredMania",
                4: "PredCombined",
            })
        )

    # Refresh filtered frames (because derived cols were added to df)
    df_main = df.loc[df_main.index].copy()
    df_subtype = df.loc[df_subtype.index].copy()

    # ----------------- STEP 1A: OVERALL REGION-LEVEL (MAIN ONLY) -----------------

    pooled_regions = None
    if region_cols:
        pooled_regions = pooled_overall(
            df_main, region_cols, weights_main, out_dir,
            name="pooled_abnormality_by_region",
            top_k=15
        )

    # ----------------- STEP 1B: OVERALL NETWORK-LEVEL (MAIN ONLY) -----------------

    pooled_networks = None
    if network_cols:
        pooled_networks = pooled_overall(
            df_main, network_cols, weights_main, out_dir,
            name="pooled_networks",
            top_k=None
        )

    # ----------------- STEP 1C: PUBLICATION BIAS (NETWORK-LEVEL, MAIN ONLY) -----------------

    pub_bias_results = None
    if network_cols:
        pub_bias_results = run_publication_bias_analysis(
            df_main, network_cols, weights_main, out_dir
        )

    # ----------------- STEP 2: SUBGROUP POOLED (PARCELS + NETWORKS) -----------------
    # Non-subtype subgrouping uses MAIN ONLY
    # BD subtype subgrouping uses SUBTYPE ONLY
    # NOTE: Using Glasser parcels + combined Yeo networks + bilateral subcorticals

    # For subgroup analysis: Glasser parcels + combined networks (not L_/R_ networks)
    subgroup_cols = network_cols + region_cols  # network_cols = combined Yeo + subcorticals; region_cols = Glasser parcels

    pooled_sub_rows = []
    if subgroup_cols:
        # BD subtype subgroup pooled (SUBTYPE ONLY)
        if "_BDTypeGroup123" in df.columns:
            pooled_by_group(df_subtype, subgroup_cols, weights_subtype,
                            "BDType123", df_subtype["_BDTypeGroup123"], pooled_sub_rows)
        if "_BDTypeGroupOther" in df.columns:
            pooled_by_group(df_subtype, subgroup_cols, weights_subtype,
                            "BD1_Other", df_subtype["_BDTypeGroupOther"], pooled_sub_rows)

        # Non-subtype subgroup pooled (MAIN ONLY)
        if "_MoodStateGroup" in df.columns:
            pooled_by_group(df_main, subgroup_cols, weights_main,
                            "MoodState", df_main["_MoodStateGroup"], pooled_sub_rows)
        if "_PredMoodGroup" in df.columns:
            pooled_by_group(df_main, subgroup_cols, weights_main,
                            "PredMood", df_main["_PredMoodGroup"], pooled_sub_rows)
        if "_Age40Group" in df.columns:
            pooled_by_group(df_main, subgroup_cols, weights_main,
                            "Age40", df_main["_Age40Group"], pooled_sub_rows)
        if "_Age3Group" in df.columns:
            pooled_by_group(df_main, subgroup_cols, weights_main,
                            "Age3", df_main["_Age3Group"], pooled_sub_rows)

    if pooled_sub_rows:
        pooled_sub = pd.DataFrame(pooled_sub_rows)
        pooled_sub.to_csv(out_dir / "pooled_by_subgroup.csv", index=False)

        # Create separate file for significant regions (mean_abs_z >= 3)
        pooled_sub_sig = pooled_sub[pooled_sub["mean_abs_z"] >= 3.0].copy()
        if not pooled_sub_sig.empty:
            pooled_sub_sig = pooled_sub_sig.sort_values(
                ["subgroup", "level", "mean_abs_z"],
                ascending=[True, True, False]
            )
            pooled_sub_sig.to_csv(out_dir / "pooled_by_subgroup_significant.csv", index=False)
            print(f"\n[INFO] Found {len(pooled_sub_sig)} significant regions (Z>=3) across subgroups")
            print(f"[INFO] Wrote to: {out_dir / 'pooled_by_subgroup_significant.csv'}")

    # ----------------- STEP 3: CONTRASTS (NETWORK-LEVEL) -----------------
    # BD subtype contrasts: SUBTYPE ONLY
    # Non-subtype contrasts: MAIN ONLY

    subtest_rows = []
    if network_cols:
        # -------- BD subtype contrasts (SUBTYPE ONLY) --------

        # BD I vs all other BD subtypes (1 = BD1, 2 = Other)
        if "dominate_bd_type_1_other" in df_subtype.columns:
            run_binary_contrast_fixed(
                df_subtype,
                network_cols,
                weights_subtype,
                "BD1_vs_AllOtherBD_Other-vs-BD1",
                df_subtype["dominate_bd_type_1_other"],
                {1: 0.0, 2: 1.0},
                subtest_rows
            )

        # BD subtype (BD1 vs BD2 vs Combined)
        if "_BDTypeGroup123" in df.columns:
            run_multilevel_pairwise(
                df_subtype,
                network_cols,
                weights_subtype,
                "BDType123",
                df_subtype["_BDTypeGroup123"],
                subtest_rows
            )

        # -------- Non-subtype contrasts (MAIN ONLY) --------

        # Mood state at recruitment
        if "_MoodStateGroup" in df.columns:
            run_multilevel_pairwise(
                df_main,
                network_cols,
                weights_main,
                "MoodState",
                df_main["_MoodStateGroup"],
                subtest_rows
            )

        # Predominant mood
        if "_PredMoodGroup" in df.columns:
            run_multilevel_pairwise(
                df_main,
                network_cols,
                weights_main,
                "PredMood",
                df_main["_PredMoodGroup"],
                subtest_rows
            )
        if "_Age3Group" in df.columns:
            run_multilevel_pairwise(
                df_main,
                network_cols,
                weights_main,
                "Age3",
                df_main["_Age3Group"],
                subtest_rows
            )

        # -------- Age >=40 vs <40 (robust inline derivation; MAIN ONLY) --------
        if "age_patients" in df_main.columns:
            age_vals = pd.to_numeric(df_main["age_patients"], errors="coerce")
            age_bin = pd.Series(
                np.where(age_vals >= 40, 1,
                         np.where(age_vals < 40, 0, np.nan)),
                index=df_main.index
            )

            # Only run if both age groups exist
            if age_bin.dropna().nunique() == 2:
                run_binary_contrast(
                    df_main,
                    network_cols,
                    weights_main,
                    "Age40_>=40-vs-<40",
                    age_bin,
                    subtest_rows
                )

        # -------- Psychosis recruited vs not (MAIN ONLY) --------
        # psychosis_recruited: 1 = yes, 0 = no
        if "psychosis_recruited" in df_main.columns:
            run_binary_contrast_fixed(
                df_main,
                network_cols,
                weights_main,
                "PsychosisRecruited_Yes-vs-No",
                df_main["psychosis_recruited"],
                {0: 0.0, 1: 1.0},
                subtest_rows
            )

    if subtest_rows:
        subtest_df = pd.DataFrame(subtest_rows)
        subtest_df["q"] = subtest_df.groupby(
            "contrast", group_keys=False
        )["p"].apply(lambda s: pd.Series(fdr_series(s), index=s.index))
        subtest_df.to_csv(out_dir / "subgroup_tests.csv", index=False)

    # ----------------- STEP 3C: COVARIATE-ADJUSTED CONTRASTS -----------------
    # BD2 vs BD1 adjusted for euthymia vs all others (SUBTYPE ONLY)

    adj_df = None
    if network_cols and "_BDTypeGroup123" in df_subtype.columns and "predominate_mood" in df_subtype.columns:
        adj_subset = df_subtype[df_subtype["_BDTypeGroup123"].isin(["BD1", "BD2"])].copy()
        print("\n[INFO] Adjusted subset _BDTypeGroup123 counts:")
        print(adj_subset["_BDTypeGroup123"].value_counts(dropna=False))

        bd2 = adj_subset["_BDTypeGroup123"].map({"BD1": 0, "BD2": 1})
        pred_mood = pd.to_numeric(adj_subset["predominate_mood"], errors="coerce")
        euthymia_binary = pred_mood.map({1: 0, 2: 1, 3: 0, 4: 0})
        w_adj = weights_subtype.loc[adj_subset.index]

        adj_rows = []
        for col in network_cols:
            y = pd.to_numeric(adj_subset[col], errors="coerce")
            d = pd.DataFrame({
                "y": y,
                "bd2": bd2,
                "euth": euthymia_binary,
                "w": w_adj,
                "subtype": adj_subset["_BDTypeGroup123"]
            }).dropna()
            if len(d) < 10 or d["bd2"].nunique() < 2:
                continue

            try:
                res = smf.wls("y ~ bd2 + euth", data=d, weights=d["w"]).fit(cov_type="HC3")
            except Exception:
                continue

            if "bd2" not in res.params:
                continue

            n_total = int(len(d))
            n_bd1 = int((d["subtype"] == "BD1").sum())
            n_bd2 = int((d["subtype"] == "BD2").sum())
            n_euth = int((d["euth"] == 1).sum())
            n_non_euth = int((d["euth"] == 0).sum())

            adj_rows.append({
                "contrast": "BD2_vs_BD1_adj_Euthymia",
                "region": col,
                "beta": float(res.params["bd2"]),
                "p": float(res.pvalues["bd2"]),
                "n": n_total,
                "n_total": n_total,
                "n_bd1": n_bd1,
                "n_bd2": n_bd2,
                "n_euthymia": n_euth,
                "n_non_euthymia": n_non_euth
            })

        if adj_rows:
            adj_df = pd.DataFrame(adj_rows)
            adj_df["q"] = fdr_series(adj_df["p"])
            adj_df.to_csv(out_dir / "subgroup_tests_covariate_adjusted_BD2vsBD1.csv", index=False)
            print("\n[INFO] Top 10 adjusted BD2 vs BD1 rows (smallest p):")
            print(
                adj_df.sort_values("p", ascending=True)
                .head(10)[["region", "beta", "p", "q", "n", "n_bd1", "n_bd2", "n_euthymia", "n_non_euthymia"]]
            )

    # --- STEP 3C continued: Age contrasts adjusted for predominant mood (MAIN ONLY) ---

    # Age >=40 vs <40, covarying for predominant mood (euthymia binary)
    adj_age40_df = None
    if network_cols and "age_patients" in df_main.columns and "predominate_mood" in df_main.columns:
        age_vals = pd.to_numeric(df_main["age_patients"], errors="coerce")
        age40_bin = pd.Series(
            np.where(age_vals >= 40, 1, np.where(age_vals < 40, 0, np.nan)),
            index=df_main.index
        )
        pred_mood_main = pd.to_numeric(df_main["predominate_mood"], errors="coerce")
        euth_main = pred_mood_main.map({1: 0, 2: 1, 3: 0, 4: 0})

        adj_age40_rows = []
        for col in network_cols:
            y = pd.to_numeric(df_main[col], errors="coerce")
            d = pd.DataFrame({
                "y": y,
                "age40": age40_bin,
                "euth": euth_main,
                "w": weights_main,
            }).dropna()
            if len(d) < 10 or d["age40"].nunique() < 2:
                continue
            try:
                res = smf.wls("y ~ age40 + euth", data=d, weights=d["w"]).fit(cov_type="HC3")
            except Exception:
                continue
            if "age40" not in res.params:
                continue

            n_total = int(len(d))
            n_ge40 = int((d["age40"] == 1).sum())
            n_lt40 = int((d["age40"] == 0).sum())
            n_euth = int((d["euth"] == 1).sum())
            n_non_euth = int((d["euth"] == 0).sum())

            adj_age40_rows.append({
                "contrast": "Age40_>=40-vs-<40_adj_PredMood",
                "region": col,
                "beta": float(res.params["age40"]),
                "p": float(res.pvalues["age40"]),
                "n": n_total,
                "n_total": n_total,
                "n_ge40": n_ge40,
                "n_lt40": n_lt40,
                "n_euthymia": n_euth,
                "n_non_euthymia": n_non_euth,
            })

        if adj_age40_rows:
            adj_age40_df = pd.DataFrame(adj_age40_rows)
            adj_age40_df["q"] = fdr_series(adj_age40_df["p"])
            adj_age40_df.to_csv(out_dir / "subgroup_tests_covariate_adjusted_Age40_by_PredMood.csv", index=False)
            print("\n[INFO] Top 10 adjusted Age>=40 vs <40 (covarying pred mood) rows (smallest p):")
            print(
                adj_age40_df.sort_values("p", ascending=True)
                .head(10)[["region", "beta", "p", "q", "n", "n_ge40", "n_lt40", "n_euthymia", "n_non_euthymia"]]
            )

    # Age3 group pairwise contrasts, covarying for predominant mood (euthymia binary)
    adj_age3_df = None
    if network_cols and "_Age3Group" in df_main.columns and "predominate_mood" in df_main.columns:
        pred_mood_main_a3 = pd.to_numeric(df_main["predominate_mood"], errors="coerce")
        euth_main_a3 = pred_mood_main_a3.map({1: 0, 2: 1, 3: 0, 4: 0})

        age3_groups = df_main["_Age3Group"].dropna().unique()
        age3_pairs = [(a, b) for i, a in enumerate(sorted(age3_groups)) for b in sorted(age3_groups)[i+1:]]

        adj_age3_rows = []
        for grp_a, grp_b in age3_pairs:
            subset_mask = df_main["_Age3Group"].isin([grp_a, grp_b])
            sub = df_main.loc[subset_mask].copy()
            w_sub = weights_main.loc[sub.index]
            grp_bin = sub["_Age3Group"].map({grp_a: 0, grp_b: 1})
            euth_sub = euth_main_a3.loc[sub.index]

            for col in network_cols:
                y = pd.to_numeric(sub[col], errors="coerce")
                d = pd.DataFrame({
                    "y": y,
                    "grp": grp_bin,
                    "euth": euth_sub,
                    "w": w_sub,
                }).dropna()
                if len(d) < 10 or d["grp"].nunique() < 2:
                    continue
                try:
                    res = smf.wls("y ~ grp + euth", data=d, weights=d["w"]).fit(cov_type="HC3")
                except Exception:
                    continue
                if "grp" not in res.params:
                    continue

                n_total = int(len(d))
                n_a = int((d["grp"] == 0).sum())
                n_b = int((d["grp"] == 1).sum())
                n_euth = int((d["euth"] == 1).sum())
                n_non_euth = int((d["euth"] == 0).sum())

                adj_age3_rows.append({
                    "contrast": f"Age3_{grp_b}-vs-{grp_a}_adj_PredMood",
                    "region": col,
                    "beta": float(res.params["grp"]),
                    "p": float(res.pvalues["grp"]),
                    "n": n_total,
                    "n_total": n_total,
                    f"n_{grp_a}": n_a,
                    f"n_{grp_b}": n_b,
                    "n_euthymia": n_euth,
                    "n_non_euthymia": n_non_euth,
                })

        if adj_age3_rows:
            adj_age3_df = pd.DataFrame(adj_age3_rows)
            adj_age3_df["q"] = adj_age3_df.groupby("contrast", group_keys=False)["p"].apply(
                lambda s: pd.Series(fdr_series(s), index=s.index)
            )
            adj_age3_df.to_csv(out_dir / "subgroup_tests_covariate_adjusted_Age3_by_PredMood.csv", index=False)
            print("\n[INFO] Top 10 adjusted Age3 pairwise (covarying pred mood) rows (smallest p):")
            print(
                adj_age3_df.sort_values("p", ascending=True)
                .head(10)[["contrast", "region", "beta", "p", "q", "n"]]
            )

    # ----------------- STEP 3B: SENSITIVITY ANALYSIS -----------------
    # Predominant euthymia vs all other studies (MAIN ONLY)

    euthymia_rows = []
    euthymia_excl_unclear_rows = []
    if network_cols and "predominate_mood" in df_main.columns:
        run_euthymia_vs_rest(
            df_main,
            network_cols,
            weights_main,
            euthymia_rows
        )
        run_euthymia_vs_rest_excluding_unclear(
            df_main,
            network_cols,
            weights_main,
            euthymia_excl_unclear_rows
        )

    if euthymia_rows:
        euthymia_df = pd.DataFrame(euthymia_rows)
        euthymia_df["q"] = fdr_series(euthymia_df["p"])
        euthymia_df.to_csv(
            out_dir / "sensitivity_pred_euthymia_vs_rest.csv",
            index=False
        )
    if euthymia_excl_unclear_rows:
        euthymia_excl_unclear_df = pd.DataFrame(euthymia_excl_unclear_rows)
        euthymia_excl_unclear_df["q"] = fdr_series(euthymia_excl_unclear_df["p"])
        euthymia_excl_unclear_df.to_csv(
            out_dir / "sensitivity_pred_euthymia_vs_rest_excl_unclear.csv",
            index=False
        )

    
    # ----------------- STEP 4: META-REGRESSIONS (NETWORK-LEVEL, MAIN ONLY) -----------------

    meta_df = None
    if network_cols:
        # First-round meta-reg: exactly your chosen set (+ pct_male derived)
        # Includes both continuous and categorical moderators; binary-coded
        # categories (e.g., psychosis_recruited, comorbidity_excluded) are
        # modeled as categorical, not continuous.
        candidate_predictors = [
            "n_patients",
            "age_patients",
            "pct_male",
            "dominate_bd_type_1_2_combined",
            "dominate_bd_type_1_other",
            "mood_state_recruited",
            "predominate_mood",
            "psychosis_recruited",
            "illness_duration_years",
            "age_onset_years",
            "comorbidity_excluded",
            "lithium_perc",
            "antipsychotic_perc",
            "antidepressant_perc",
            "nos_total",
        ]

        present = [p for p in candidate_predictors if p in df_main.columns]
        missing = [p for p in candidate_predictors if p not in df_main.columns]

        print("\n[INFO] Meta-reg predictors (present):")
        print("  " + ", ".join(present) if present else "  (none)")

        if missing:
            print("[WARN] Meta-reg predictors missing from df_main (skipped):")
            print("  " + ", ".join(missing))

        predictors = present
        meta_rows = []
        allowed_meta_cols = network_cols

        for pred in predictors:
            args_list = [(pred, col, df_main, weights_main) for col in allowed_meta_cols]
            if not args_list:
                continue

            with Pool(cpu_count()) as pool:
                out_lists = pool.map(meta_worker, args_list)

            for lst in out_lists:
                meta_rows.extend(lst)

        if meta_rows:
            meta_df = pd.DataFrame(meta_rows)
            meta_df["q"] = meta_df.groupby(
                "predictor", group_keys=False
            )["p"].apply(lambda s: pd.Series(fdr_series(s), index=s.index))

            meta_df.sort_values(["predictor", "q", "p", "beta"]).to_csv(
                out_dir / "meta_regression_results.csv", index=False
            )

    # ----------------- STEP 4B: NOS-ADJUSTED SENSITIVITY (MAIN ONLY) -----------------

    if args.nos_sensitivity:
        if "nos_total" not in df.columns:
            print("[WARN] --nos-sensitivity requested but nos_total column not found. Skipping.")
        else:
            nos_main = pd.to_numeric(df_main["nos_total"], errors="coerce")
            nos_subtype = pd.to_numeric(df_subtype["nos_total"], errors="coerce")
            nos_avail = nos_main.notna().sum()
            print(f"\n[NOS SENSITIVITY] nos_total available for {nos_avail}/{len(df_main)} main rows")

            # 4B-i: NOS-adjusted pooled region-level
            if region_cols:
                pooled_overall_nos_adjusted(
                    df_main, region_cols, weights_main, nos_main, out_dir,
                    name="pooled_abnormality_by_region_nos_adjusted", top_k=15
                )

            # 4B-ii: NOS-adjusted pooled network-level
            if network_cols:
                pooled_overall_nos_adjusted(
                    df_main, network_cols, weights_main, nos_main, out_dir,
                    name="pooled_networks_nos_adjusted", top_k=None
                )

            # 4B-iii: NOS-adjusted contrasts (network-level)
            nos_subtest_rows = []
            if network_cols:
                # BD subtype contrasts (SUBTYPE ONLY)
                if "_BDTypeGroup123" in df.columns:
                    run_multilevel_pairwise_nos_adjusted(
                        df_subtype, network_cols, weights_subtype, "BDType123",
                        df_subtype["_BDTypeGroup123"], nos_subtype, nos_subtest_rows
                    )
                if "dominate_bd_type_1_other" in df_subtype.columns:
                    g_bd1other = pd.to_numeric(df_subtype["dominate_bd_type_1_other"], errors="coerce")
                    run_binary_contrast_nos_adjusted(
                        df_subtype, network_cols, weights_subtype,
                        "BD1_vs_AllOtherBD_Other-vs-BD1",
                        g_bd1other.map({1: 0.0, 2: 1.0}), nos_subtype, nos_subtest_rows
                    )

                # Non-subtype contrasts (MAIN ONLY)
                if "_MoodStateGroup" in df.columns:
                    run_multilevel_pairwise_nos_adjusted(
                        df_main, network_cols, weights_main, "MoodState",
                        df_main["_MoodStateGroup"], nos_main, nos_subtest_rows
                    )
                if "_PredMoodGroup" in df.columns:
                    run_multilevel_pairwise_nos_adjusted(
                        df_main, network_cols, weights_main, "PredMood",
                        df_main["_PredMoodGroup"], nos_main, nos_subtest_rows
                    )
                if "_Age3Group" in df.columns:
                    run_multilevel_pairwise_nos_adjusted(
                        df_main, network_cols, weights_main, "Age3",
                        df_main["_Age3Group"], nos_main, nos_subtest_rows
                    )
                if "age_patients" in df_main.columns:
                    age_vals = pd.to_numeric(df_main["age_patients"], errors="coerce")
                    age_bin = pd.Series(
                        np.where(age_vals >= 40, 1, np.where(age_vals < 40, 0, np.nan)),
                        index=df_main.index
                    )
                    if age_bin.dropna().nunique() == 2:
                        run_binary_contrast_nos_adjusted(
                            df_main, network_cols, weights_main,
                            "Age40_>=40-vs-<40", age_bin, nos_main, nos_subtest_rows
                        )
                if "psychosis_recruited" in df_main.columns:
                    run_binary_contrast_nos_adjusted(
                        df_main, network_cols, weights_main,
                        "PsychosisRecruited_Yes-vs-No",
                        pd.to_numeric(df_main["psychosis_recruited"], errors="coerce").map({0: 0.0, 1: 1.0}),
                        nos_main, nos_subtest_rows
                    )

            if nos_subtest_rows:
                nos_sub_df = pd.DataFrame(nos_subtest_rows)
                nos_sub_df["q"] = nos_sub_df.groupby(
                    "contrast", group_keys=False
                )["p"].apply(lambda s: pd.Series(fdr_series(s), index=s.index))
                nos_sub_df.to_csv(out_dir / "subgroup_tests_nos_adjusted.csv", index=False)
                print(f"[NOS SENSITIVITY] Wrote {len(nos_sub_df)} NOS-adjusted contrast rows")

    # ----------------- STEP 5: LOSO (REGION-LEVEL, MAIN ONLY) -----------------

    if args.loso and region_cols:
        ids = df_main[id_col].dropna().astype(str).unique().tolist()
        loso_rows = []
        for rid in ids:
            sub = df_main[df_main[id_col].astype(str) != str(rid)]
            for col in region_cols:
                x = pd.to_numeric(sub[col], errors="coerce")
                w = weights_main.loc[sub.index]
                m = x.notna() & (w > 0)
                x = x[m].to_numpy(float)
                w = w[m].to_numpy(float)
                loso_rows.append({
                    "left_out": rid,
                    "region": col,
                    "loso_mean_abs_z": wmean(x, w) if x.size else np.nan,
                })
        pd.DataFrame(loso_rows).to_csv(out_dir / "loso_pooled_by_region.csv", index=False)

    # ----------------- TERMINAL SUMMARY -----------------

    print("\n================ META-ANALYSIS SUMMARY ================\n")
    print(f"[INFO] Total rows in CSV: {len(df)}")
    print(f"[INFO] main_analysis==1 rows: {len(df_main)}")
    print(f"[INFO] subtype_analysis==1 rows: {len(df_subtype)}")

    if pooled_regions is not None and not pooled_regions.empty:
        print("\nTop 10 Convergent Regions (main_analysis==1, parcel-level):")
        for _, row in pooled_regions.head(10)[["region", "mean_abs_z", "n_conv", "n_all"]].iterrows():
            print(
                f"  {row['region']:<40} | "
                f"mean|z|={row['mean_abs_z']:.3f} | "
                f"n_conv(Z>=3)={int(row['n_conv'])} | "
                f"n_all={int(row['n_all'])}"
            )
    else:
        print("No pooled region-level results found.")

    print("\nTop Network-Level Abnormality (main_analysis==1):\n")
    if pooled_networks is not None and not pooled_networks.empty:
        for _, row in pooled_networks.sort_values("mean_abs_z", ascending=False).head(10)[
            ["region", "mean_abs_z", "n_conv", "n_all"]
        ].iterrows():
            print(
                f"  {row['region']:<40} | "
                f"mean|z|={row['mean_abs_z']:.3f} | "
                f"n_conv(Z>=3)={int(row['n_conv'])} | "
                f"n_all={int(row['n_all'])}"
            )
    else:
        print("No pooled network-level results found.\n")

    print("\n========================================================\n")
    print(f"[OK] Wrote results to: {out_dir}")


# ======================== CLI ========================

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--input", required=True,
                   help="Path to input CSV with study-level absolute z-scores + clinical moderators.")
    p.add_argument("--outdir", default="results", help="Output directory.")
    p.add_argument("--id-col", default="study_id", help="Column name for study ID.")
    p.add_argument("--loso", action="store_true",
                   help="If set, run leave-one-study-out (LOSO) pooled analysis at region-level.")
    p.add_argument("--nos-sensitivity", action="store_true",
                   help="Run NOS-adjusted sensitivity analyses (requires nos_total column).")
    args = p.parse_args()
    main(args)
