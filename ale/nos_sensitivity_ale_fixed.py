#!/usr/bin/env python3
"""
NOS (Newcastle-Ottawa Scale) sensitivity analysis for ALE results.

Post-hoc analysis: extract per-study modeled activation (MA) values at
significant clusters and HCP-MMP1 ROIs, then regress against NOS scores
to test whether convergence is driven by study quality.

Compares NOS-adjusted vs unadjusted pooled means and reports whether
findings change after controlling for quality.

Inputs:
  - Coordinates CSV with nos_total and sample_size columns
  - ALE results directory (for significant cluster mask)
  - HCP-MMP1 atlas + labels

Outputs:
  - nos_sensitivity_clusters.csv
  - nos_sensitivity_rois.csv
  - nos_sensitivity_summary.txt
"""

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd
import nibabel as nib
from scipy import ndimage
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

from nimare.dataset import Dataset
from nimare.meta.kernel import ALEKernel


def norm_id(s):
    s = str(s).strip().lower()
    s = re.sub(r"[\s\-]+", "_", s)
    s = re.sub(r"_+", "_", s)
    return re.sub(r"[_\.\-]+$", "", s)


def build_dataset(df):
    coords_dict = {}
    for sid, subdf in df.groupby("study_id"):
        sample_size = int(subdf["sample_size"].iloc[0])
        coords_dict[sid] = {
            "contrasts": {
                "1": {
                    "coords": {
                        "space": "mni152_2mm",
                        "x": subdf["x"].astype(float).tolist(),
                        "y": subdf["y"].astype(float).tolist(),
                        "z": subdf["z"].astype(float).tolist(),
                    },
                    "metadata": {"sample_sizes": [sample_size]},
                }
            }
        }
    return Dataset(coords_dict)


def run_nos_regression(ma_values, nos_values, weights):
    """Run unadjusted and NOS-adjusted WLS on MA values.

    Returns dict with unadjusted_mean, adjusted_mean, pct_change,
    nos_beta, nos_p, n.
    """
    mask = np.isfinite(ma_values) & np.isfinite(nos_values) & (weights > 0)
    if mask.sum() < 8:
        return None

    y = ma_values[mask]
    nos = nos_values[mask]
    w = weights[mask]

    # Unadjusted: intercept-only WLS
    X_int = sm.add_constant(np.ones(len(y)))
    try:
        res_unadj = sm.WLS(y, X_int[:, :1], weights=w).fit()
        unadj_mean = float(res_unadj.params[0])
    except Exception:
        return None

    # NOS-adjusted: centre NOS so intercept = adjusted mean at mean(NOS)
    nos_c = nos - nos.mean()
    X_nos = sm.add_constant(nos_c)
    try:
        res_adj = sm.WLS(y, X_nos, weights=w).fit(cov_type="HC3")
    except Exception:
        return None

    adj_mean = float(res_adj.params[0])
    nos_beta = float(res_adj.params[1])
    nos_p = float(res_adj.pvalues[1])

    pct_change = ((adj_mean - unadj_mean) / abs(unadj_mean) * 100
                  if abs(unadj_mean) > 1e-12 else 0.0)

    return {
        "n": int(mask.sum()),
        "unadjusted_mean": unadj_mean,
        "adjusted_mean": adj_mean,
        "pct_change": pct_change,
        "nos_beta": nos_beta,
        "nos_p": nos_p,
        "mean_nos": float(nos.mean()),
    }


def main():
    p = argparse.ArgumentParser(description="NOS sensitivity analysis for ALE")
    p.add_argument("--input", required=True, help="Coordinates CSV with nos_total")
    p.add_argument("--ale-dir", required=True,
                   help="ALE results directory containing ale_zmap_cluster_fwe_size.nii.gz")
    p.add_argument("--atlas", required=True, help="HCP-MMP1 atlas nifti")
    p.add_argument("--labels", required=True, help="HCP-MMP1 labels TSV")
    p.add_argument("--out", required=True, help="Output directory")
    p.add_argument("--use-main-only", action="store_true")
    args = p.parse_args()

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)

    # ── Load and filter coordinates ──
    df = pd.read_csv(args.input)
    for c in ["x", "y", "z"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df["sample_size"] = pd.to_numeric(df["sample_size"], errors="coerce").astype("Int64")
    df["nos_total"] = pd.to_numeric(df["nos_total"], errors="coerce")
    df = df.dropna(subset=["study_id", "x", "y", "z", "sample_size"]).copy()

    if args.use_main_only:
        df = df[pd.to_numeric(df["main_analysis"], errors="coerce").fillna(0).astype(int).eq(1)].copy()

    # Drop studies without NOS
    nos_missing = df[df["nos_total"].isna()]["study_id"].unique()
    if len(nos_missing) > 0:
        print(f"[WARN] {len(nos_missing)} studies missing NOS, excluding: {list(nos_missing)}")
        df = df[df["nos_total"].notna()].copy()

    n_studies = df["study_id"].nunique()
    print(f"[INFO] {n_studies} studies, {len(df)} foci")

    # Per-study metadata (nos_total, sample_size)
    study_meta = df.groupby("study_id").agg(
        nos_total=("nos_total", "first"),
        sample_size=("sample_size", "first"),
    ).reset_index()

    # ── Build NiMARE dataset and generate per-study MA maps ──
    print("[INFO] Building NiMARE dataset...")
    dataset = build_dataset(df)
    study_ids = list(dataset.ids)

    print(f"[INFO] Generating per-study MA maps for {len(study_ids)} studies...")
    kernel = ALEKernel()
    ma_maps = kernel.transform(dataset, return_type="array")  # (n_studies, n_voxels)
    print(f"[INFO] MA maps shape: {ma_maps.shape}")

    # Get the masker for voxel-to-image mapping
    masker = dataset.masker

    # ── Load significant cluster mask ──
    ale_dir = Path(args.ale_dir)
    # FIX (rev1, Nov 2026): the cluster-level FWE map is unthresholded; every
    # cluster that entered the Monte-Carlo test has a value > 0, so the old
    # `> 0` mask picked up non-significant clusters. Threshold the cluster-level
    # -log10(p) map at p < .05 and take peak z/coords from the uncorrected z map,
    # exactly as report_clusters_fixed.py does.
    logp_path = ale_dir / "ale_logpmap_cluster_fwe_size.nii.gz"
    z_path = ale_dir / "ale_zmap.nii.gz"
    for pth in (logp_path, z_path):
        if not pth.exists():
            print(f"[ERROR] {pth} not found")
            return

    cluster_img = nib.load(str(logp_path))
    logp_data = cluster_img.get_fdata()
    sig_mask = logp_data > -np.log10(0.05)   # cluster-level FWE p < .05
    cluster_data = nib.load(str(z_path)).get_fdata() * sig_mask   # uncorrected z inside sig clusters
    print(f"[INFO] Significant voxels (cluster FWE p<.05): {int(sig_mask.sum())}")

    # Label connected components
    labeled, n_clusters = ndimage.label(sig_mask)
    print(f"[INFO] {n_clusters} significant clusters found")

    # ── Load atlas ──
    atlas_img = nib.load(args.atlas)
    atlas_data = atlas_img.get_fdata().astype(int)
    labels_df = pd.read_csv(args.labels, sep="\t")

    # ── Align study order with MA maps ──
    # NiMARE appends "-1" (contrast ID) to study IDs; strip it for matching
    def strip_contrast(sid):
        return sid.rsplit("-", 1)[0] if "-" in sid else sid

    nos_arr = np.array([study_meta.loc[study_meta["study_id"] == strip_contrast(sid), "nos_total"].values[0]
                        for sid in study_ids])
    weight_arr = np.array([study_meta.loc[study_meta["study_id"] == strip_contrast(sid), "sample_size"].values[0]
                           for sid in study_ids]).astype(float)

    # ── Transform MA maps back to image space for extraction ──
    # ma_maps is in masked voxel space; we need to inverse_transform
    print("[INFO] Extracting MA values at clusters and ROIs...")

    # Get the mask data to map voxel indices back to 3D
    mask_img = masker.mask_img
    mask_data = mask_img.get_fdata().astype(bool)

    # Expand MA maps to full 3D for each study
    # ma_maps shape: (n_studies, n_masked_voxels)
    n_masked = mask_data.sum()
    assert ma_maps.shape[1] == n_masked, f"MA voxels {ma_maps.shape[1]} != mask voxels {n_masked}"

    # Create index mapping: masked voxel index -> 3D coordinate
    mask_indices = np.where(mask_data)  # tuple of (x_indices, y_indices, z_indices)

    # ── Cluster-level analysis ──
    cluster_rows = []
    for cl_id in range(1, n_clusters + 1):
        cl_mask_3d = (labeled == cl_id)
        cl_size = cl_mask_3d.sum()

        # Find peak voxel
        cl_vals = cluster_data * cl_mask_3d
        peak_idx = np.unravel_index(np.argmax(cl_vals), cl_vals.shape)
        peak_z = float(cl_vals[peak_idx])

        # Convert peak voxel to MNI
        peak_mni = nib.affines.apply_affine(cluster_img.affine, peak_idx)

        # Extract mean MA per study within this cluster
        # Find which masked voxels fall within the cluster
        in_cluster = cl_mask_3d[mask_indices[0], mask_indices[1], mask_indices[2]]
        if in_cluster.sum() == 0:
            continue

        study_ma_means = ma_maps[:, in_cluster].mean(axis=1)

        result = run_nos_regression(study_ma_means, nos_arr, weight_arr)
        if result is None:
            continue

        result.update({
            "cluster_id": cl_id,
            "cluster_size_voxels": int(cl_size),
            "peak_z": peak_z,
            "peak_x": float(peak_mni[0]),
            "peak_y": float(peak_mni[1]),
            "peak_z_coord": float(peak_mni[2]),
        })
        cluster_rows.append(result)

    cluster_df = pd.DataFrame(cluster_rows)
    if not cluster_df.empty:
        _, cluster_df["nos_p_fdr"], _, _ = multipletests(cluster_df["nos_p"], method="fdr_bh")
        cluster_df = cluster_df.sort_values("peak_z", ascending=False)
        col_order = ["cluster_id", "cluster_size_voxels", "peak_z",
                      "peak_x", "peak_y", "peak_z_coord",
                      "n", "unadjusted_mean", "adjusted_mean", "pct_change",
                      "nos_beta", "nos_p", "nos_p_fdr", "mean_nos"]
        cluster_df = cluster_df[[c for c in col_order if c in cluster_df.columns]]
        cluster_df.to_csv(outdir / "nos_sensitivity_clusters.csv", index=False)
        print(f"[OK] Wrote {len(cluster_df)} cluster results")

    # ── ROI-level analysis ──
    roi_rows = []
    for _, roi in labels_df.iterrows():
        roi_id = int(roi["roi_id"])
        roi_name = roi["roi_name"]

        roi_mask_3d = (atlas_data == roi_id)
        if roi_mask_3d.sum() == 0:
            continue

        in_roi = roi_mask_3d[mask_indices[0], mask_indices[1], mask_indices[2]]
        if in_roi.sum() == 0:
            continue

        study_ma_means = ma_maps[:, in_roi].mean(axis=1)

        # Skip ROIs with near-zero signal (no study contributes)
        if np.max(study_ma_means) < 1e-10:
            continue

        result = run_nos_regression(study_ma_means, nos_arr, weight_arr)
        if result is None:
            continue

        result.update({"roi_id": roi_id, "roi_name": roi_name})
        roi_rows.append(result)

    roi_df = pd.DataFrame(roi_rows)
    if not roi_df.empty:
        _, roi_df["nos_p_fdr"], _, _ = multipletests(roi_df["nos_p"], method="fdr_bh")
        roi_df = roi_df.sort_values("unadjusted_mean", ascending=False)
        col_order = ["roi_id", "roi_name", "n",
                      "unadjusted_mean", "adjusted_mean", "pct_change",
                      "nos_beta", "nos_p", "nos_p_fdr", "mean_nos"]
        roi_df = roi_df[[c for c in col_order if c in roi_df.columns]]
        roi_df.to_csv(outdir / "nos_sensitivity_rois.csv", index=False)
        print(f"[OK] Wrote {len(roi_df)} ROI results")

    # ── Summary report ──
    lines = []
    lines.append("=" * 60)
    lines.append("NOS SENSITIVITY ANALYSIS SUMMARY")
    lines.append("=" * 60)
    lines.append(f"Studies: {n_studies}")
    lines.append(f"NOS total range: {nos_arr.min():.0f}-{nos_arr.max():.0f} "
                 f"(mean={nos_arr.mean():.2f}, median={np.median(nos_arr):.0f})")
    lines.append(f"Significant clusters: {n_clusters}")
    lines.append("")

    # Cluster results
    if not cluster_df.empty:
        lines.append("--- CLUSTER-LEVEL RESULTS ---")
        sig_clusters = cluster_df[cluster_df["nos_p_fdr"] < 0.05]
        lines.append(f"Clusters with significant NOS effect (FDR<0.05): {len(sig_clusters)}/{len(cluster_df)}")
        lines.append("")

        for _, row in cluster_df.iterrows():
            sig_flag = " *FDR<0.05*" if row["nos_p_fdr"] < 0.05 else ""
            direction = "higher NOS → more MA" if row["nos_beta"] > 0 else "higher NOS → less MA"
            lines.append(
                f"  Cluster {int(row['cluster_id'])}: {int(row['cluster_size_voxels'])} voxels, "
                f"peak z={row['peak_z']:.2f} at ({row['peak_x']:.0f},{row['peak_y']:.0f},{row['peak_z_coord']:.0f})"
            )
            lines.append(
                f"    Unadjusted mean MA: {row['unadjusted_mean']:.6f}  |  "
                f"Adjusted mean MA: {row['adjusted_mean']:.6f}  |  "
                f"Change: {row['pct_change']:.1f}%"
            )
            lines.append(
                f"    NOS beta={row['nos_beta']:.6f}, p={row['nos_p']:.4f}, "
                f"p_FDR={row['nos_p_fdr']:.4f} ({direction}){sig_flag}"
            )
            lines.append("")
    else:
        lines.append("No significant clusters found in ALE results.")
        lines.append("")

    # ROI summary (top 15 + any with significant NOS)
    if not roi_df.empty:
        lines.append("--- ROI-LEVEL RESULTS (top 15 by unadjusted mean MA) ---")
        sig_rois = roi_df[roi_df["nos_p_fdr"] < 0.05]
        lines.append(f"ROIs with significant NOS effect (FDR<0.05): {len(sig_rois)}/{len(roi_df)}")
        lines.append("")

        for _, row in roi_df.head(15).iterrows():
            sig_flag = " *FDR<0.05*" if row["nos_p_fdr"] < 0.05 else ""
            lines.append(
                f"  {row['roi_name']}: unadj={row['unadjusted_mean']:.6f}, "
                f"adj={row['adjusted_mean']:.6f}, "
                f"change={row['pct_change']:.1f}%, "
                f"NOS p_FDR={row['nos_p_fdr']:.4f}{sig_flag}"
            )
        lines.append("")

        # Check if ranking changes
        roi_df_copy = roi_df.head(15).copy()
        unadj_rank = roi_df_copy["roi_name"].tolist()
        adj_ranked = roi_df_copy.sort_values("adjusted_mean", ascending=False)["roi_name"].tolist()
        if unadj_rank == adj_ranked:
            lines.append("Top-15 ROI ranking: UNCHANGED after NOS adjustment.")
        else:
            lines.append("Top-15 ROI ranking: CHANGED after NOS adjustment.")
            lines.append(f"  Unadjusted top-3: {', '.join(unadj_rank[:3])}")
            lines.append(f"  Adjusted top-3:   {', '.join(adj_ranked[:3])}")
        lines.append("")

    # Overall conclusion
    lines.append("--- OVERALL CONCLUSION ---")
    any_sig = False
    if not cluster_df.empty and (cluster_df["nos_p_fdr"] < 0.05).any():
        any_sig = True
    if not roi_df.empty and (roi_df["nos_p_fdr"] < 0.05).any():
        any_sig = True

    if any_sig:
        lines.append(
            "Some regions show a significant association between study quality (NOS) "
            "and modeled activation. Results at these regions may be partially driven "
            "by study quality differences. See detailed tables for specifics."
        )
    else:
        lines.append(
            "No significant association between study quality (NOS) and modeled "
            "activation was found at any cluster or ROI (FDR<0.05). ALE convergence "
            "findings appear robust to study quality variation."
        )

    # Report mean percent change
    if not cluster_df.empty:
        mean_pct = cluster_df["pct_change"].abs().mean()
        lines.append(f"Mean absolute percent change at clusters: {mean_pct:.1f}%")

    lines.append("=" * 60)

    summary_text = "\n".join(lines)
    (outdir / "nos_sensitivity_summary.txt").write_text(summary_text)
    print(f"\n{summary_text}")
    print(f"\n[OK] Summary written to {outdir / 'nos_sensitivity_summary.txt'}")


if __name__ == "__main__":
    main()
