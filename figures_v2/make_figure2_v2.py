# -*- coding: utf-8 -*-
"""Figure 2 (revision 1, dataset v2): left, network-level pooled Z by analysis type (combined |Z|, positive, negative; bootstrap 95% CI)
from revision_E_direction/pooled_networks_by_direction.csv; right, parcel-level mean |Z| (HCP-MMP1, 360 parcels) on the fsaverage
inflated surface from meta_analysis_results_with_thal_combined/pooled_abnormality_by_region.csv, with a calibrated colour bar.
Usage: python3 make_figure2.py <project root> <out.png>"""
import sys
import numpy as np, pandas as pd, nibabel as nib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import cm, colors
from nilearn import plotting

ROOT = sys.argv[1]; OUT = sys.argv[2]
REV = f"{ROOT}/04_manuscript/NatureMH/Revision_One/revision_1"
ATL = f"{ROOT}/00_raw_data/atlases/cluster_atlases/fsaverage"
NET = ["Visual", "DorsalAttention", "Control", "VentralAttention", "Default", "Somatomotor", "Limbic"]
DISP = {"Visual": "Visual", "DorsalAttention": "Dorsal Attention", "Control": "Control", "VentralAttention": "Ventral Attention",
        "Default": "Default Mode", "Somatomotor": "Somatomotor", "Limbic": "Limbic"}

# ---------------------------------------------------------------- data
d = pd.read_csv(f"{ROOT}/03_final_results/revision_E_direction/pooled_networks_by_direction.csv")   # dataset v2 (115 experiments)
assert int(d.n.iloc[0]) == 115, d.n.iloc[0]
par = pd.read_csv(f"{ROOT}/03_final_results/meta_analysis_results_with_thal_combined/pooled_abnormality_by_region.csv")
par = par[par.region.str.contains("_Region_")].copy()
assert len(par) == 360, len(par)
vals = {}
for h, H in [("lh", "L"), ("rh", "R")]:
    lab, ctab, names = nib.freesurfer.read_annot(f"{ATL}/label/{h}.HCP-MMP1.annot")
    names = [n.decode() for n in names]
    assert names[0] == "???" and len(names) == 181
    lut = np.full(181, np.nan)
    for k in range(1, 181):                     # L_Region_k == annotation label k (mri_segstats row order, label 0 excluded)
        lut[k] = float(par.loc[par.region == f"{H}_Region_{k}", "mean_abs_z"].iloc[0])
    v = lut[lab]; v[lab == 0] = np.nan           # medial wall
    vals[h] = v
allv = np.concatenate([vals["lh"], vals["rh"]]); allv = allv[~np.isnan(allv)]
vmin, vmax = float(np.floor(allv.min() * 10) / 10), float(np.ceil(allv.max() * 10) / 10)
print(f"parcel mean |Z| range {allv.min():.2f}-{allv.max():.2f}; colour scale {vmin}-{vmax}")

# ---------------------------------------------------------------- figure
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11})
fig = plt.figure(figsize=(14.31, 5.06), dpi=300)
gs = fig.add_gridspec(2, 3, width_ratios=[1.45, 1, 1], height_ratios=[1, 1], left=0.055, right=0.985, bottom=0.15, top=0.94, wspace=0.02, hspace=0.02)

# left: grouped bars
ax = fig.add_subplot(gs[:, 0])
x = np.arange(len(NET)); wbar = 0.26
spec = [("combined", "Combined (absolute)", "#3b73b0"), ("increase_only", "Positive", "#e07b2a"), ("decrease_only", "Negative", "#5aa469")]
for i, (dirn, lab, col) in enumerate(spec):
    sub = d[d.direction == dirn].set_index("network").loc[NET]
    ax.bar(x + (i - 1) * wbar, sub.weighted_mean_z, wbar, color=col, label=lab,
           yerr=[sub.weighted_mean_z - sub.ci_lo, sub.ci_hi - sub.weighted_mean_z], capsize=2.5, error_kw=dict(lw=0.9, capthick=0.9, ecolor="black"))
ax.set_xticks(x); ax.set_xticklabels([DISP[n].replace(" ", "\n") for n in NET], fontsize=9.5)
ax.set_ylabel("Mean network Z (sample-size-weighted; 95% CI)", fontsize=10)
ax.set_ylim(0, 4.3); ax.yaxis.grid(True, lw=0.5, alpha=0.5); ax.set_axisbelow(True)
for s in ("top", "right"): ax.spines[s].set_visible(False)
ax.legend(frameon=False, fontsize=9.5, loc="upper right")
ax.text(-0.08, 1.02, "a", transform=ax.transAxes, fontsize=14, fontweight="bold")

# right: four surface views
views = [(0, 1, "lh", "lateral", "LH lateral"), (0, 2, "rh", "lateral", "RH lateral"), (1, 1, "lh", "medial", "LH medial"), (1, 2, "rh", "medial", "RH medial")]
for r, c, h, view, title in views:
    axs = fig.add_subplot(gs[r, c], projection="3d")
    mesh = f"{ATL}/surf/{h}.inflated"; sulc = nib.freesurfer.read_morph_data(f"{ATL}/surf/{h}.sulc")
    plotting.plot_surf(mesh, surf_map=vals[h], bg_map=sulc, hemi="left" if h == "lh" else "right", view=view, cmap="YlOrRd",
                       vmin=vmin, vmax=vmax, colorbar=False, axes=axs, figure=fig, bg_on_data=False)
    axs.set_title(title, fontsize=10, pad=0)
fig.text(0.415, 0.95, "b", fontsize=14, fontweight="bold")
# colour bar with real ticks
cax = fig.add_axes([0.60, 0.10, 0.26, 0.028])
sm = cm.ScalarMappable(cmap="YlOrRd", norm=colors.Normalize(vmin=vmin, vmax=vmax)); sm.set_array([])
cb = fig.colorbar(sm, cax=cax, orientation="horizontal"); cb.set_label("Parcel mean |Z| (HCP-MMP1)", fontsize=9.5); cb.ax.tick_params(labelsize=9)
fig.savefig(OUT, dpi=300, facecolor="white")
print("written", OUT)
