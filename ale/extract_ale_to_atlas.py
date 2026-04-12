#!/usr/bin/env python3
"""
Extract mean ALE z-values within each ROI of a parcellation atlas.

Usage (example):
    python extract_ale_to_atlas.py \
        --zmap ale_results/ale_zmap_voxel_fwe.nii.gz \
        --atlas atlases/HCPMMP1_MNI152_2mm_resamp.nii.gz \
        --labels atlases/HCPMMP1_labels.tsv \
        --id-col roi_id --name-col roi_name \
        --atlas-name HCPMMP1 \
        --out ale_results/ale_glasser_meanz.csv
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import nibabel as nib


def infer_columns(df, id_col, name_col):
    """
    Try to infer numeric ID and name columns if not explicitly given.
    """
    # ID column
    if id_col is not None:
        if id_col not in df.columns:
            raise ValueError(f"Requested id_col '{id_col}' not found in labels file.")
        id_column = id_col
    else:
        candidates = []
        for col in df.columns:
            if pd.api.types.is_integer_dtype(df[col]) or pd.api.types.is_numeric_dtype(df[col]):
                candidates.append(col)
        if not candidates:
            raise ValueError(
                "Could not infer an ID column (no numeric columns). "
                "Please specify --id-col explicitly."
            )
        id_column = candidates[0]

    # Name column
    if name_col is not None:
        if name_col not in df.columns:
            raise ValueError(f"Requested name_col '{name_col}' not found in labels file.")
        name_column = name_col
    else:
        candidates = []
        for col in df.columns:
            if not pd.api.types.is_numeric_dtype(df[col]):
                candidates.append(col)
        if not candidates:
            name_column = id_column
        else:
            name_column = candidates[0]

    return id_column, name_column


def extract_means(zmap_path, atlas_path, labels_path=None,
                  id_col=None, name_col=None, atlas_name=None):
    """
    Compute mean ALE z-value per ROI in 'atlas_path'.
    Returns a DataFrame with columns:
      ['atlas', 'roi_id', 'roi_name', 'n_voxels', 'mean_z'].
    """
    zmap_path = Path(zmap_path)
    atlas_path = Path(atlas_path)

    print(f"[INFO] Loading ALE z-map: {zmap_path}")
    z_img = nib.load(str(zmap_path))
    z_data = np.asanyarray(z_img.get_fdata(), dtype=float)

    print(f"[INFO] Loading atlas: {atlas_path}")
    atlas_img = nib.load(str(atlas_path))
    atlas_data = np.asanyarray(atlas_img.get_fdata())

    if z_data.shape != atlas_data.shape:
        raise ValueError(
            f"Shape mismatch between z-map {z_data.shape} "
            f"and atlas {atlas_data.shape}. Check registration/resampling."
        )

    if not np.allclose(z_img.affine, atlas_img.affine):
        print("[WARN] Affines differ between z-map and atlas. "
              "Values may be misaligned if not in same space.")

    # Mask out voxels where z-map is NaN
    valid_mask = ~np.isnan(z_data)

    # Get ROI IDs and names
    if labels_path is not None:
        labels_path = Path(labels_path)
        print(f"[INFO] Loading labels: {labels_path}")
        labels_df = pd.read_csv(labels_path, sep=None, engine="python")
        id_column, name_column = infer_columns(labels_df, id_col, name_col)

        rois = labels_df[[id_column, name_column]].copy()
        rois.columns = ["roi_id", "roi_name"]
    else:
        print("[INFO] No labels file provided. Using unique non-zero atlas values as ROI IDs.")
        unique_vals = np.unique(atlas_data)
        unique_vals = unique_vals[unique_vals != 0]
        rois = pd.DataFrame({"roi_id": unique_vals, "roi_name": unique_vals.astype(str)})

    rois["roi_id"] = rois["roi_id"].astype(int)

    result_rows = []

    for _, row in rois.iterrows():
        roi_id = int(row["roi_id"])
        roi_name = str(row["roi_name"])

        roi_mask = (atlas_data == roi_id) & valid_mask
        n_voxels = int(roi_mask.sum())

        if n_voxels == 0:
            mean_z = np.nan
        else:
            mean_z = float(z_data[roi_mask].mean())

        result_rows.append(
            {
                "atlas": atlas_name if atlas_name is not None else atlas_path.stem,
                "roi_id": roi_id,
                "roi_name": roi_name,
                "n_voxels": n_voxels,
                "mean_z": mean_z,
            }
        )

    result_df = pd.DataFrame(result_rows).sort_values("roi_id").reset_index(drop=True)
    return result_df


def main():
    parser = argparse.ArgumentParser(
        description="Extract mean ALE z-values within each ROI of a parcellation atlas."
    )
    parser.add_argument("--zmap", required=True,
                        help="Path to ALE z-map NIfTI (e.g., ale_zmap_voxel_fwe.nii.gz).")
    parser.add_argument("--atlas", required=True,
                        help="Path to atlas NIfTI in same space as z-map.")
    parser.add_argument("--labels",
                        help="Optional: path to ROI labels file (CSV/TSV).")
    parser.add_argument("--out", required=True,
                        help="Output CSV file.")
    parser.add_argument("--id-col",
                        help="Name of numeric ROI-ID column in labels file.")
    parser.add_argument("--name-col",
                        help="Name of ROI-name column in labels file.")
    parser.add_argument("--atlas-name",
                        help="Optional: atlas name to include in the 'atlas' column.")

    args = parser.parse_args()

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    df = extract_means(
        zmap_path=args.zmap,
        atlas_path=args.atlas,
        labels_path=args.labels,
        id_col=args.id_col,
        name_col=args.name_col,
        atlas_name=args.atlas_name,
    )

    df.to_csv(out_path, index=False)
    print(f"[OK] Saved ALE→ROI means to: {out_path}")
    print(df.head())


if __name__ == "__main__":
    main()
