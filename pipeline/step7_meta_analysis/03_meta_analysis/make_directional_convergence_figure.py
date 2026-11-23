#!/usr/bin/env python3
"""
make_directional_convergence_figure.py

Creates a 2-panel publication-ready figure showing directional convergence
of network-level results from CBNM meta-analysis.

Panel A: Grouped bar chart of mean Z by network and analysis type
Panel B: Count of networks exceeding convergence threshold (Z >= 3.0)
"""

import os
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib as mpl
import numpy as np

# ---------------------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------------------
BASE_DIR = os.path.dirname(os.path.abspath(__file__))
FOLDERS = {
    "Combined (absolute)": "meta_analysis_results_combined",
    "Positive": "meta_analysis_results_pos",
    "Negative": "meta_analysis_results_neg",
}

# Column name mapping — robust to common variants
REGION_COLS = ["region", "network", "Region", "Network"]
MEAN_Z_COLS = ["mean_abs_z", "mean_z", "Mean Absolute Z", "Mean Z"]
CI_LO_COLS  = ["ci_lo", "ci_lower", "lower_ci", "95% CI lower"]
CI_HI_COLS  = ["ci_hi", "ci_upper", "upper_ci", "95% CI upper"]

# Canonical network labels and mapping from raw names
CANONICAL_NETWORKS = [
    "Visual", "Dorsal Attention", "Somatomotor", "Control",
    "Ventral Attention", "Default", "Limbic",
]
NETWORK_MAP = {
    "Visual": "Visual",
    "DorsalAttention": "Dorsal Attention",
    "Dorsal Attention": "Dorsal Attention",
    "Somatomotor": "Somatomotor",
    "Control": "Control",
    "Frontoparietal Control": "Control",
    "FrontoparietalControl": "Control",
    "VentralAttention": "Ventral Attention",
    "Ventral Attention": "Ventral Attention",
    "Salience": "Salience",  # keep separate unless merging needed
    "Default": "Default",
    "Default Mode": "Default",
    "DefaultMode": "Default",
    "Limbic": "Limbic",
}
# Subcortical regions to exclude
EXCLUDE = {"Caudate", "Putamen", "Hippocampus", "Amygdala",
           "Thalamus", "Accumbens", "Pallidum", "Brain Stem"}

THRESHOLD = 3.0

# ---------------------------------------------------------------------------
# HELPER FUNCTIONS
# ---------------------------------------------------------------------------

def find_col(df, candidates):
    """Return the first column name in df that matches any candidate."""
    for c in candidates:
        if c in df.columns:
            return c
    return None


def load_and_standardize(folder_path):
    """Load pooled_networks.csv and standardize columns/names."""
    csv_path = os.path.join(folder_path, "pooled_networks.csv")
    if not os.path.exists(csv_path):
        print(f"  WARNING: {csv_path} not found")
        return None

    df = pd.read_csv(csv_path)
    print(f"  Columns: {list(df.columns)}")

    # Map columns
    region_col = find_col(df, REGION_COLS)
    mean_col   = find_col(df, MEAN_Z_COLS)
    ci_lo_col  = find_col(df, CI_LO_COLS)
    ci_hi_col  = find_col(df, CI_HI_COLS)

    if region_col is None or mean_col is None:
        print(f"  ERROR: Could not find region or mean Z column")
        return None

    out = pd.DataFrame()
    out["network_raw"] = df[region_col].astype(str)
    out["mean_z"] = df[mean_col].astype(float)

    has_ci = ci_lo_col is not None and ci_hi_col is not None
    if has_ci:
        out["ci_lower"] = df[ci_lo_col].astype(float)
        out["ci_upper"] = df[ci_hi_col].astype(float)
    else:
        out["ci_lower"] = np.nan
        out["ci_upper"] = np.nan
        print("  NOTE: CI columns not found — error bars will be omitted")

    # Standardize network names
    out["network"] = out["network_raw"].map(NETWORK_MAP)

    # Exclude subcortical and unmapped
    excluded = out[out["network_raw"].isin(EXCLUDE) | out["network"].isna()]
    if len(excluded):
        print(f"  Excluding: {list(excluded['network_raw'].values)}")
    out = out[~out["network_raw"].isin(EXCLUDE) & out["network"].notna()].copy()

    # Keep only canonical cortical networks
    out = out[out["network"].isin(CANONICAL_NETWORKS)].copy()

    return out[["network", "mean_z", "ci_lower", "ci_upper"]].reset_index(drop=True)


# ---------------------------------------------------------------------------
# STEP 1 — Load data
# ---------------------------------------------------------------------------
print("=" * 60)
print("STEP 1: Inspecting inputs")
print("=" * 60)

all_data = {}
for label, folder_name in FOLDERS.items():
    folder_path = os.path.join(BASE_DIR, folder_name)
    print(f"\n[{label}] -> {folder_name}")
    if not os.path.isdir(folder_path):
        print(f"  Folder NOT found — skipping")
        continue
    print(f"  Folder found")
    df = load_and_standardize(folder_path)
    if df is not None:
        all_data[label] = df
        print(f"  Networks loaded: {list(df['network'].values)}")
        print(df.to_string(index=False))

if "Combined (absolute)" not in all_data:
    raise RuntimeError("Combined results are required but not found.")

# ---------------------------------------------------------------------------
# STEP 2 — Build aligned dataset
# ---------------------------------------------------------------------------
print("\n" + "=" * 60)
print("STEP 2: Standardizing and aligning")
print("=" * 60)

# Order networks by Combined mean Z (descending)
combined_order = (
    all_data["Combined (absolute)"]
    .sort_values("mean_z", ascending=False)["network"]
    .tolist()
)
# Ensure all 7 canonical networks are represented (even if missing from combined)
for n in CANONICAL_NETWORKS:
    if n not in combined_order:
        combined_order.append(n)

print(f"Network order (by Combined Z): {combined_order}")

# Build tidy source data
rows = []
for label, df in all_data.items():
    for _, row in df.iterrows():
        rows.append({
            "analysis_type": label,
            "network": row["network"],
            "mean_z": row["mean_z"],
            "ci_lower": row["ci_lower"],
            "ci_upper": row["ci_upper"],
            "exceeds_threshold": row["mean_z"] >= THRESHOLD,
        })
source_df = pd.DataFrame(rows)

# ---------------------------------------------------------------------------
# STEP 3 & 4 — Create figure
# ---------------------------------------------------------------------------
print("\n" + "=" * 60)
print("STEP 3–4: Creating figure")
print("=" * 60)

# Colors — muted, print-friendly
COLORS = {
    "Combined (absolute)": "#2c5f8a",  # steel blue
    "Positive": "#c06030",              # warm terracotta
    "Negative": "#5a8a5a",              # sage green
}

# Set up figure
mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "font.size": 9,
    "axes.linewidth": 0.8,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
})

fig, (ax_a, ax_b) = plt.subplots(1, 2, figsize=(12, 5),
                                  gridspec_kw={"width_ratios": [3, 1], "wspace": 0.35})

# ---- PANEL A: Grouped bar chart ----
analysis_types = [k for k in FOLDERS.keys() if k in all_data]
n_groups = len(combined_order)
n_bars = len(analysis_types)
bar_width = 0.22
x = np.arange(n_groups)

for i, atype in enumerate(analysis_types):
    df = all_data[atype]
    means = []
    ci_los = []
    ci_his = []
    for net in combined_order:
        match = df[df["network"] == net]
        if len(match) == 1:
            means.append(match["mean_z"].values[0])
            ci_los.append(match["ci_lower"].values[0])
            ci_his.append(match["ci_upper"].values[0])
        else:
            means.append(0)
            ci_los.append(np.nan)
            ci_his.append(np.nan)

    means = np.array(means)
    ci_los = np.array(ci_los)
    ci_his = np.array(ci_his)

    # Error bars (distance from mean)
    has_ci = not np.all(np.isnan(ci_los))
    if has_ci:
        yerr = np.array([means - ci_los, ci_his - means])
        yerr = np.clip(yerr, 0, None)  # safety
    else:
        yerr = None

    offset = (i - (n_bars - 1) / 2) * bar_width
    bars = ax_a.bar(x + offset, means, bar_width,
                    label=atype, color=COLORS[atype],
                    yerr=yerr, capsize=2.5, error_kw={"linewidth": 0.8},
                    edgecolor="white", linewidth=0.4, zorder=3)

# Threshold line
ax_a.axhline(y=THRESHOLD, color="#888888", linestyle="--", linewidth=0.9, zorder=2)
ax_a.text(n_groups - 0.5, THRESHOLD + 0.08, "Convergence threshold",
          ha="right", va="bottom", fontsize=7.5, color="#666666", style="italic")

ax_a.set_xticks(x)
ax_a.set_xticklabels(combined_order, fontsize=8.5)
ax_a.set_ylabel("Mean network Z", fontsize=10)
ax_a.set_ylim(0, None)
ax_a.legend(fontsize=8, frameon=False, loc="upper right")
ax_a.set_title("Network-level convergence by analysis type", fontsize=11, fontweight="bold", pad=10)
ax_a.spines["top"].set_visible(False)
ax_a.spines["right"].set_visible(False)
ax_a.yaxis.grid(True, linewidth=0.3, alpha=0.5, zorder=0)
ax_a.set_axisbelow(True)

# Panel label
ax_a.text(-0.06, 1.05, "A", transform=ax_a.transAxes,
          fontsize=14, fontweight="bold", va="top")

# ---- PANEL B: Count of networks exceeding threshold ----
counts = {}
for atype in analysis_types:
    df = all_data[atype]
    # Only count canonical cortical networks
    df_cortical = df[df["network"].isin(CANONICAL_NETWORKS)]
    counts[atype] = int((df_cortical["mean_z"] >= THRESHOLD).sum())

bar_x = np.arange(len(analysis_types))
bar_vals = [counts[a] for a in analysis_types]
bar_colors = [COLORS[a] for a in analysis_types]

bars_b = ax_b.bar(bar_x, bar_vals, 0.55, color=bar_colors,
                  edgecolor="white", linewidth=0.4, zorder=3)

# Count labels above bars
for bx, bv, bar in zip(bar_x, bar_vals, bars_b):
    ax_b.text(bx, bv + 0.12, str(bv), ha="center", va="bottom",
              fontsize=10, fontweight="bold")

ax_b.set_xticks(bar_x)
ax_b.set_xticklabels([a.replace(" (absolute)", "\n(absolute)") for a in analysis_types],
                     fontsize=8, ha="center")
ax_b.set_ylabel("Number of networks with\nmean Z ≥ 3.0", fontsize=9)
ax_b.set_ylim(0, max(bar_vals) + 1.5)
ax_b.set_title("Networks exceeding\nconvergence threshold", fontsize=11, fontweight="bold", pad=10)
ax_b.spines["top"].set_visible(False)
ax_b.spines["right"].set_visible(False)
ax_b.yaxis.set_major_locator(mpl.ticker.MaxNLocator(integer=True))

# Panel label
ax_b.text(-0.15, 1.05, "B", transform=ax_b.transAxes,
          fontsize=14, fontweight="bold", va="top")

plt.tight_layout()

# ---------------------------------------------------------------------------
# STEP 5 — Save outputs
# ---------------------------------------------------------------------------
print("\n" + "=" * 60)
print("STEP 5: Saving outputs")
print("=" * 60)

out_png = os.path.join(BASE_DIR, "figure_directional_convergence_main.png")
out_pdf = os.path.join(BASE_DIR, "figure_directional_convergence_main.pdf")
out_csv = os.path.join(BASE_DIR, "figure_directional_convergence_source_data.csv")

fig.savefig(out_png, dpi=300, bbox_inches="tight", facecolor="white")
fig.savefig(out_pdf, bbox_inches="tight", facecolor="white")
source_df.to_csv(out_csv, index=False)

print(f"  PNG: {out_png}")
print(f"  PDF: {out_pdf}")
print(f"  CSV: {out_csv}")

plt.close(fig)

# ---------------------------------------------------------------------------
# STEP 6 — Summary
# ---------------------------------------------------------------------------
print("\n" + "=" * 60)
print("STEP 6: Summary")
print("=" * 60)

print(f"\n1. Folders found: {list(all_data.keys())}")
print(f"2. Input files: pooled_networks.csv from each folder")
print(f"3. Standardized networks included: {combined_order}")

print(f"\n4. Networks exceeding threshold (Z >= {THRESHOLD}):")
for atype in analysis_types:
    df = all_data[atype]
    above = df[df["mean_z"] >= THRESHOLD]["network"].tolist()
    print(f"   {atype}: {above if above else 'None'}")

print(f"\n5. Output files:")
print(f"   {out_png}")
print(f"   {out_pdf}")
print(f"   {out_csv}")
print("\nDone.")
