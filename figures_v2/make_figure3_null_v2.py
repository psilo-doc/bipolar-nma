#!/usr/bin/env python3
"""
Figure 3 — observed network values against the matched random-seed null.
a: pooled mean |Z| per region, observed (bars, 95% CI) with the null mean over 20 relocation sets (marker).
b: excess (observed − null) with bootstrap 95% CI, all studies.
c: excess by mood state (euthymic vs symptomatic), own null.
Inputs: analyse_null.py / analyse_null_subgroups.py outputs. Usage:
  python3 make_figure3_null.py --analysis null_check/results/analysis_primary --out figures_rev1/Figure3_rev1.png
"""
import argparse
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

NET = ["Visual", "DorsalAttention", "Control", "Somatomotor", "VentralAttention", "Default", "Limbic"]
SUB = ["Thalamus", "Putamen", "Caudate", "Hippocampus", "Amygdala", "Pallidum"]
DISP = {"DorsalAttention": "Dorsal attention", "VentralAttention": "Ventral attention", "Default": "Default mode"}
C_OBS, C_NULL, C_EU, C_SY = "#4C72B0", "#444444", "#8C8C8C", "#C44E52"


def rng(s):
    lo, hi = str(s).replace("−", "-").split("–"); return float(lo), float(hi)


def main(a):
    A = Path(a.analysis)
    t12 = pd.read_csv(A / "TableS12_observed_vs_null.csv").set_index("region")
    t13 = pd.read_csv(A / "TableS13a_subgroups_vs_own_null.csv")
    N_STUDIES = a.n_studies
    regions = [r for r in NET + SUB if r in t12.index]
    order = sorted(regions, key=lambda r: -t12.loc[r, "observed"]) if a.sort else regions
    x = np.arange(len(order)); lab = [DISP.get(r, r) for r in order]
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
    fig, axes = plt.subplots(1, 3, figsize=(15.5, 5.6), dpi=300, gridspec_kw=dict(width_ratios=[1.35, 1, 1]))

    # a — observed vs null
    ax = axes[0]
    obs = t12.loc[order, "observed"].to_numpy(); oci = np.array([rng(s) for s in t12.loc[order, "observed_ci"]])
    nul = t12.loc[order, "null"].to_numpy(); nrg = np.array([rng(s) for s in t12.loc[order, "null_range"]])
    ax.bar(x, obs, 0.62, color=C_OBS, label=f"Observed ({int(t12.loc[order[0], 'obs_conv']) if False else N_STUDIES} studies)", yerr=[obs - oci[:, 0], oci[:, 1] - obs], capsize=2.5,
           error_kw=dict(lw=0.9, capthick=0.9, ecolor="black"))
    ax.plot(x, nul, "D", color="white", mec=C_NULL, mew=1.6, ms=6, label="Random seeds, matched (mean of 20 relocation sets)")
    ax.set_xticks(x); ax.set_xticklabels(lab, fontsize=8.5, rotation=45, ha="right", rotation_mode="anchor"); ax.set_ylabel("Pooled mean |Z| (sample-size-weighted; 95% CI)")
    ax.legend(frameon=False, fontsize=8.5, loc="upper right", bbox_to_anchor=(1.0, 1.0)); ax.set_ylim(0, max(oci[:, 1].max(), nrg[:, 1].max()) * 1.22); ax.spines[["top", "right"]].set_visible(False)
    ax.text(-0.1, 1.02, "a", transform=ax.transAxes, fontsize=14, fontweight="bold")

    # b — excess, all studies
    ax = axes[1]
    d = t12.loc[order, "diff"].to_numpy(); lo = t12.loc[order, "diff_ci_lo"].to_numpy(); hi = t12.loc[order, "diff_ci_hi"].to_numpy()
    sig = (lo > 0) | (hi < 0)
    ax.axhline(0, color="black", lw=0.8)
    ax.errorbar(x, d, yerr=[d - lo, hi - d], fmt="o", color=C_OBS, ecolor=C_OBS, capsize=2.5, ms=5.5, lw=1.1)
    ax.scatter(x[sig], d[sig], s=70, facecolors="none", edgecolors="black", lw=1.2, zorder=5)
    ax.set_xticks(x); ax.set_xticklabels(lab, fontsize=8.5, rotation=45, ha="right", rotation_mode="anchor"); ax.set_ylabel("Observed − random-seed null (95% CI)")
    ax.spines[["top", "right"]].set_visible(False); ax.text(-0.12, 1.02, "b", transform=ax.transAxes, fontsize=14, fontweight="bold")
    ax.set_title("All studies", fontsize=10)

    # c — excess by mood state
    ax = axes[2]
    ax.axhline(0, color="black", lw=0.8)
    for i, (g, col, lab_g) in enumerate([("Predominantly euthymic", C_EU, "Euthymic"), ("Symptomatic (depressed or manic)", C_SY, "Symptomatic")]):
        s = t13[t13.group == g].set_index("region").loc[order]
        k = int(s.k.iloc[0]); off = (i - 0.5) * 0.3
        ax.errorbar(x + off, s.excess, yerr=[s.excess - s.ci_lo, s.ci_hi - s.excess], fmt="o", color=col, ecolor=col, capsize=2,
                    ms=5, lw=1.0, label=f"{lab_g} (k = {k})")
        sg = ((s.ci_lo > 0) | (s.ci_hi < 0)).to_numpy()
        ax.scatter((x + off)[sg], s.excess.to_numpy()[sg], s=65, facecolors="none", edgecolors="black", lw=1.2, zorder=5)
    ax.set_xticks(x); ax.set_xticklabels(lab, fontsize=8.5, rotation=45, ha="right", rotation_mode="anchor"); ax.set_ylabel("Observed − own random-seed null (95% CI)")
    ax.legend(frameon=False, fontsize=8.5, loc="upper left"); ax.spines[["top", "right"]].set_visible(False)
    ax.text(-0.12, 1.02, "c", transform=ax.transAxes, fontsize=14, fontweight="bold"); ax.set_title("By mood state at scanning", fontsize=10)
    for ax in axes[1:]:
        ax.set_ylim(min(ax.get_ylim()[0], -0.9), max(ax.get_ylim()[1], 1.0))
    fig.tight_layout(w_pad=2.0)
    out = Path(a.out); out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=300, facecolor="white"); fig.savefig(out.with_suffix(".pdf"), facecolor="white")
    print("wrote", out)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--analysis", required=True); ap.add_argument("--n-studies", type=int, default=115)
    ap.add_argument("--out", required=True); ap.add_argument("--sort", action="store_true", help="order regions by observed value")
    main(ap.parse_args())
