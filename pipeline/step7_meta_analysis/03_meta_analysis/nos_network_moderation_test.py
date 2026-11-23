#!/usr/bin/env python3
"""
NOS moderation test for Yeo networks (main analysis only).

Mirrors the ALE NOS sensitivity described in eMethods §9.2:
  "per-study modeled-activation values at each region were regressed on NOS
   total score using WLS (sample size as weight) with FDR correction across
   regions"

For CBNM, the equivalent is: per-study |Z| at each of the 13 combined L+R
networks regressed on nos_total (WLS, weights = n_patients), FDR-corrected
across networks.

Outputs:
  nos_network_moderation.csv  -- beta, se, t, p, q per network + adjusted mean
  nos_network_moderation_summary.txt -- human-readable summary
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

YEO_NETWORKS = ["Visual","Somatomotor","DorsalAttention","VentralAttention",
                "Limbic","Control","Default"]
SUBCORTICALS = ["Thalamus","Caudate","Putamen","Pallidum","Hippocampus","Amygdala"]

def combine_lr(df, names):
    out = []
    for n in names:
        l, r = f"L_{n}", f"R_{n}"
        cols = [c for c in (l, r) if c in df.columns]
        if cols:
            df[n] = df[cols].mean(axis=1, skipna=True)
            out.append(n)
    return out

def wls_nos(y, nos, w):
    """Weighted least-squares: |y| ~ nos. Returns beta, se, p, n, means."""
    y = pd.to_numeric(y, errors="coerce").abs()
    nos = pd.to_numeric(nos, errors="coerce")
    w  = pd.to_numeric(w, errors="coerce")
    m = y.notna() & nos.notna() & (w > 0)
    y, nos, w = y[m], nos[m], w[m]
    if len(y) < 10 or nos.nunique() < 2:
        return {"n": int(m.sum()), "beta": np.nan, "se": np.nan, "t": np.nan,
                "p": np.nan, "mean_abs_z": np.nan, "adj_mean": np.nan,
                "nos_mean": np.nan}
    X = sm.add_constant(nos - nos.mean())  # centred => intercept = adj mean at mean NOS
    res = sm.WLS(y, X, weights=w).fit(cov_type="HC3")
    return {
        "n": int(m.sum()),
        "beta": float(res.params.iloc[1]),
        "se":   float(res.bse.iloc[1]),
        "t":    float(res.tvalues.iloc[1]),
        "p":    float(res.pvalues.iloc[1]),
        "mean_abs_z": float(y.mean()),
        "adj_mean":   float(res.params.iloc[0]),  # intercept at mean NOS
        "nos_mean":   float(nos.mean()),
    }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True, help="merged_zstats_clinical_with_thal.csv")
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    df = pd.read_csv(args.input, low_memory=False)
    print(f"Rows in CSV: {len(df)}")

    if "main_analysis" not in df.columns:
        raise SystemExit("Missing 'main_analysis' column.")
    df = df[pd.to_numeric(df["main_analysis"], errors="coerce").fillna(0).astype(int) == 1].copy()
    print(f"Rows with main_analysis==1: {len(df)}")

    if "nos_total" not in df.columns:
        raise SystemExit("Missing 'nos_total' column.")
    if "n_patients" not in df.columns:
        raise SystemExit("Missing 'n_patients' column.")

    yeo_cols  = combine_lr(df, YEO_NETWORKS)
    subc_cols = combine_lr(df, SUBCORTICALS)
    nets = yeo_cols + subc_cols
    print(f"Networks (combined L+R) to test: {len(nets)}  -> {nets}")

    nos = pd.to_numeric(df["nos_total"], errors="coerce")
    w   = pd.to_numeric(df["n_patients"], errors="coerce")

    rows = []
    for n in nets:
        r = wls_nos(df[n], nos, w)
        r["network"] = n
        r["domain"]  = "Yeo" if n in yeo_cols else "Subcortical"
        rows.append(r)
    out = pd.DataFrame(rows)

    # FDR across all networks
    pvals = out["p"].to_numpy()
    mask_p = ~np.isnan(pvals)
    qvals = np.full_like(pvals, np.nan, dtype=float)
    if mask_p.sum() > 0:
        _, q_sub, _, _ = multipletests(pvals[mask_p], method="fdr_bh")
        qvals[mask_p] = q_sub
    out["q_bh"] = qvals
    out["sig_p05"]  = out["p"]    < 0.05
    out["sig_q05"]  = out["q_bh"] < 0.05

    out = out[["domain","network","n","mean_abs_z","adj_mean","nos_mean",
               "beta","se","t","p","q_bh","sig_p05","sig_q05"]]\
             .sort_values("p", na_position="last").reset_index(drop=True)

    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)
    out.to_csv(outdir / "nos_network_moderation.csv", index=False)

    lines = []
    lines.append(f"NOS moderation of network-level convergence (main_analysis==1, n={len(df)})")
    lines.append("Model: |Z_network_i| ~ nos_total, WLS weighted by n_patients, HC3 SE")
    lines.append("FDR (BH) across %d networks\n" % len(out))
    lines.append("Results sorted by p-value:\n")
    with pd.option_context("display.width", 140, "display.max_columns", 15):
        lines.append(out.to_string(index=False,
            float_format=lambda x: f"{x:.4f}" if isinstance(x, float) else str(x)))
    sig_p = out[out["sig_p05"]]
    sig_q = out[out["sig_q05"]]
    lines.append(f"\nNetworks with uncorrected p<.05: {len(sig_p)}")
    if len(sig_p): lines.append("  " + ", ".join(sig_p["network"].tolist()))
    lines.append(f"Networks surviving FDR q<.05: {len(sig_q)}")
    if len(sig_q): lines.append("  " + ", ".join(sig_q["network"].tolist()))

    txt = "\n".join(lines)
    (outdir / "nos_network_moderation_summary.txt").write_text(txt)
    print("\n" + txt)
    print(f"\n[OK] Wrote: {outdir/'nos_network_moderation.csv'}")
    print(f"[OK] Wrote: {outdir/'nos_network_moderation_summary.txt'}")

if __name__ == "__main__":
    main()
