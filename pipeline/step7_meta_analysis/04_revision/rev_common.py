"""Shared helpers for the NMH revision scripts (B, C, D, E, G). Mirrors the
derivations in cbnm_meta_v2_thal.py so results are comparable with the submitted run."""
import re
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import fdrcorrection

YEO = ["Visual", "Somatomotor", "DorsalAttention", "VentralAttention", "Limbic", "Control", "Default"]
SUBCORT = ["Thalamus", "Caudate", "Putamen", "Pallidum", "Hippocampus", "Amygdala"]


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


def load(path, seed_volume=None):
    """Load merged CSV, add combined L/R network columns, derived groups, covariates, weights, masks."""
    df = pd.read_csv(path)
    df["study_id"] = df["study_id"].astype(str)
    nets = add_combined(df, YEO)
    subc = add_combined(df, SUBCORT)
    ages = pd.to_numeric(df["age_patients"], errors="coerce")
    df["_Age40Group"] = np.where(ages >= 40, ">=40", np.where(ages < 40, "<40", None))
    df["_Age3Group"] = np.where(ages <= 20, "0-20", np.where(ages < 40, "21-40", np.where(ages >= 40, ">=40", None)))
    df["_BDTypeGroup123"] = pd.to_numeric(df["dominate_bd_type_1_2_combined"], errors="coerce").map({1: "BD1", 2: "BD2", 3: "Combined"})
    df["_MoodStateGroup"] = pd.to_numeric(df["mood_state_recruited"], errors="coerce").map({1: "Depressed", 2: "Euthymic", 3: "Mania/Hypomania", 4: "NR/Combined"})
    df["_PredMoodGroup"] = pd.to_numeric(df["predominate_mood"], errors="coerce").map({1: "PredDepressed", 2: "PredEuthymic", 3: "PredMania", 4: "PredCombined"})
    df["pct_male"] = pd.to_numeric(df["male_n_patients"], errors="coerce") / pd.to_numeric(df["n_patients"], errors="coerce") * 100
    df["coordinate_study"] = pd.to_numeric(df["coordinate_study"], errors="coerce")
    df["modality"] = df["coordinate_study"].map({1: "coordinate", 0: "CT"})
    if seed_volume:
        sv = pd.read_csv(seed_volume)
        sv["_k"] = sv["study_id"].map(norm_id)
        df["_k"] = df["study_id"].map(norm_id)
        df = df.merge(sv[["_k", "seed_vox", "n_peaks"]], on="_k", how="left")
        df["log_seed_vox"] = np.log(pd.to_numeric(df["seed_vox"], errors="coerce"))
        df["n_foci"] = pd.to_numeric(df["n_peaks"], errors="coerce")
    df["w"] = pd.to_numeric(df["n_patients"], errors="coerce").fillna(0.0)
    df["_main"] = pd.to_numeric(df["main_analysis"], errors="coerce").fillna(0).eq(1)
    df["_subtype"] = pd.to_numeric(df["subtype_analysis"], errors="coerce").fillna(0).eq(1)
    return df, nets, subc


def wmean(x, w):
    x = np.asarray(x, float); w = np.asarray(w, float)
    return float(np.sum(w * x) / np.sum(w))


def boot_ci(x, w, n_boot=10000, alpha=0.05, seed=7):
    """Study-level weighted bootstrap CI of the weighted mean (resample studies with replacement)."""
    rng = np.random.default_rng(seed)
    x = np.asarray(x, float); w = np.asarray(w, float); n = len(x)
    idx = rng.integers(0, n, size=(n_boot, n))
    xb = x[idx]; wb = w[idx]
    stats = np.sum(wb * xb, axis=1) / np.sum(wb, axis=1)
    return float(np.quantile(stats, alpha / 2)), float(np.quantile(stats, 1 - alpha / 2))


def wls_fit(y, X, w):
    Xw = X * w[:, None]
    inv = np.linalg.pinv(X.T @ Xw)
    H = inv @ Xw.T
    return H @ y, H


def freedman_lane_p(y, X_full, w, col, n_perm, rng):
    """Permutation p for coefficient `col` (Freedman–Lane; WLS throughout; vectorised)."""
    n = len(y)
    keep = [j for j in range(X_full.shape[1]) if j != col]
    b_full, H_full = wls_fit(y, X_full, w)
    b_red, _ = wls_fit(y, X_full[:, keep], w)
    fit_red = X_full[:, keep] @ b_red
    resid = y - fit_red
    perms = np.argsort(rng.random((n_perm, n)), axis=1)
    b_star = (fit_red[None, :] + resid[perms]) @ H_full[col]
    return float(b_full[col]), float((np.sum(np.abs(b_star) >= np.abs(b_full[col])) + 1) / (n_perm + 1))


def long_format(df, cols, id_col="study_id", value_name="z"):
    out = df[[id_col, "w", "modality"] + cols].melt(id_vars=[id_col, "w", "modality"], var_name="network", value_name=value_name)
    return out.dropna(subset=[value_name])
