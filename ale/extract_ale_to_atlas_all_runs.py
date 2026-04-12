#!/usr/bin/env python3
"""
Extract mean ALE z-values within each ROI of a parcellation atlas
FOR: overall + ALL subgroup ALE outputs produced by your "run all subgroups" ALE runner.

What it does
- Walks an ALE output root directory (the one containing "overall/" and subgroup folders)
- Finds every ALE z-map (default: ale_zmap_voxel_fwe.nii.gz)
- For each map, computes mean z within each ROI of a provided atlas (+ optional labels)
- Writes one CSV per ALE run, mirroring the ALE directory structure
  e.g.
    <ale_root>/overall/<prefix>_<atlasname>_meanz.csv
    <ale_root>/_PredMoodGroup/Euthymic/<prefix>_<atlasname>_meanz.csv
- Also writes a master manifest CSV summarizing all extracted outputs.

Example
python extract_ale_to_atlas_all_runs.py \
  --ale-root ale_out \
  --atlas atlases/HCPMMP1_MNI152_2mm_resamp.nii.gz \
  --labels atlases/HCPMMP1_labels.tsv \
  --id-col roi_id --name-col roi_name \
  --atlas-name HCPMMP1 \
  --zmap-name ale_zmap_voxel_fwe.nii.gz \
  --out-suffix ale_glasser_meanz.csv \
  --write-master

NiBabel / NumPy / Pandas only.
"""

import argparse
import re
from pathlib import Path
from typing import Optional, Tuple, List, Dict

import numpy as np
import pandas as pd
import nibabel as nib


def infer_columns(df: pd.DataFrame, id_col: Optional[str], name_col: Optional[str]) -> Tuple[str, str]:
    """Infer numeric ID and name columns if not explicitly given."""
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
        name_column = candidates[0] if candidates else id_column

    return id_column, name_column


def load_rois_from_labels(labels_path: Path, id_col: Optional[str], name_col: Optional[str]) -> pd.DataFrame:
    labels_df = pd.read_csv(labels_path, sep=None, engine="python")
    id_column, name_column = infer_columns(labels_df, id_col, name_col)

    rois = labels_df[[id_column, name_column]].copy()
    rois.columns = ["roi_id", "roi_name"]
    rois["roi_id"] = pd.to_numeric(rois["roi_id"], errors="coerce").astype("Int64")
    rois = rois.dropna(subset=["roi_id"]).copy()
    rois["roi_id"] = rois["roi_id"].astype(int)
    rois["roi_name"] = rois["roi_name"].astype(str)
    rois = rois.drop_duplicates(subset=["roi_id"]).sort_values("roi_id").reset_index(drop=True)
    return rois


def load_rois_from_atlas(atlas_data: np.ndarray) -> pd.DataFrame:
    unique_vals = np.unique(atlas_data)
    unique_vals = unique_vals[unique_vals != 0]
    # Keep integers only (common for label atlases)
    unique_vals_int = np.array(unique_vals, dtype=int)
    rois = pd.DataFrame({"roi_id": unique_vals_int, "roi_name": unique_vals_int.astype(str)})
    rois = rois.drop_duplicates(subset=["roi_id"]).sort_values("roi_id").reset_index(drop=True)
    return rois


def extract_means_single(
    zmap_path: Path,
    atlas_path: Path,
    atlas_data: np.ndarray,
    atlas_affine: np.ndarray,
    rois: pd.DataFrame,
    atlas_name: Optional[str] = None,
    warn_affine: bool = True,
) -> pd.DataFrame:
    """Compute mean z per ROI for one z-map."""
    z_img = nib.load(str(zmap_path))
    z_data = np.asanyarray(z_img.get_fdata(), dtype=float)

    if z_data.shape != atlas_data.shape:
        raise ValueError(
            f"Shape mismatch: z-map {z_data.shape} vs atlas {atlas_data.shape} "
            f"for zmap={zmap_path} atlas={atlas_path}"
        )

    if warn_affine and (not np.allclose(z_img.affine, atlas_affine)):
        print(f"[WARN] Affines differ (z-map vs atlas). Potential misalignment:\n  z={zmap_path}\n  a={atlas_path}")

    valid_mask = ~np.isnan(z_data)

    out_rows = []
    atlas_label = atlas_name if atlas_name is not None else atlas_path.stem

    # IMPORTANT: atlas values might be float; compare via == is ok if label atlas is integer-coded,
    # but we cast roi_id to int and compare against atlas_data values.
    for _, r in rois.iterrows():
        roi_id = int(r["roi_id"])
        roi_name = str(r["roi_name"])

        roi_mask = (atlas_data == roi_id) & valid_mask
        n_voxels = int(roi_mask.sum())

        mean_z = float(z_data[roi_mask].mean()) if n_voxels > 0 else np.nan

        out_rows.append(
            {
                "atlas": atlas_label,
                "roi_id": roi_id,
                "roi_name": roi_name,
                "n_voxels": n_voxels,
                "mean_z": mean_z,
            }
        )

    return pd.DataFrame(out_rows).sort_values("roi_id").reset_index(drop=True)


def detect_run_type(rel_parts: List[str]) -> Tuple[str, Optional[str], Optional[str]]:
    """
    Given relative path parts under ale_root, infer:
      - run_type: 'overall' or 'subgroup'
      - subgroup_col: e.g., '_PredMoodGroup' (if subgroup)
      - subgroup_level: e.g., 'Euthymic' (if subgroup)
    Expected layouts:
      overall/<files>
      <subgroup_col>/<level>/<files>
    """
    if len(rel_parts) >= 1 and rel_parts[0] == "overall":
        return "overall", None, None
    if len(rel_parts) >= 2:
        return "subgroup", rel_parts[0], rel_parts[1]
    return "unknown", None, None


def main():
    ap = argparse.ArgumentParser(
        description="Extract mean ALE z-values within each ROI for overall + ALL subgroup ALE runs under an ALE output root."
    )
    ap.add_argument("--ale-root", required=True, help="Root output dir from ALE runner (contains overall/ and subgroup dirs).")
    ap.add_argument("--atlas", required=True, help="Atlas NIfTI in same space as z-maps.")
    ap.add_argument("--labels", default=None, help="Optional labels CSV/TSV for the atlas.")
    ap.add_argument("--id-col", default=None, help="ROI ID column in labels file.")
    ap.add_argument("--name-col", default=None, help="ROI name column in labels file.")
    ap.add_argument("--atlas-name", default=None, help="Name to store in 'atlas' column.")
    ap.add_argument("--zmap-name", default="ale_zmap_voxel_fwe.nii.gz",
                    help="Filename to search for within each ALE run directory.")
    ap.add_argument("--out-suffix", default=None,
                    help="Output filename to write in each run dir. If not set, uses '<atlas-name>_meanz.csv'.")
    ap.add_argument("--prefix", default=None,
                    help="Optional prefix for per-run CSVs (e.g., 'ale'). Results in '<prefix>_<suffix>'.")
    ap.add_argument("--write-master", action="store_true",
                    help="If set, write a master manifest CSV under ale-root.")
    ap.add_argument("--master-name", default="ale_roi_extraction_manifest.csv",
                    help="Master manifest filename (only if --write-master).")
    ap.add_argument("--skip-existing", action="store_true",
                    help="If set, do not recompute outputs that already exist.")
    ap.add_argument("--no-affine-warn", action="store_true",
                    help="If set, suppress affine mismatch warnings.")

    args = ap.parse_args()

    ale_root = Path(args.ale_root)
    atlas_path = Path(args.atlas)

    if not ale_root.exists():
        raise FileNotFoundError(f"--ale-root not found: {ale_root}")
    if not atlas_path.exists():
        raise FileNotFoundError(f"--atlas not found: {atlas_path}")

    # Decide suffix
    atlas_label = args.atlas_name if args.atlas_name else atlas_path.stem
    default_suffix = f"{atlas_label}_meanz.csv"
    out_suffix = args.out_suffix if args.out_suffix else default_suffix

    if args.prefix:
        out_filename = f"{args.prefix}_{out_suffix}"
    else:
        out_filename = out_suffix

    # Load atlas once (for ROI discovery + ROI extraction)
    print(f"[INFO] Loading atlas once for ROI discovery: {atlas_path}")
    atlas_img = nib.load(str(atlas_path))
    atlas_data = np.asanyarray(atlas_img.get_fdata())
    atlas_data_int = atlas_data.astype(int)

    # Build ROI table once
    if args.labels:
        labels_path = Path(args.labels)
        if not labels_path.exists():
            raise FileNotFoundError(f"--labels not found: {labels_path}")
        print(f"[INFO] Loading labels: {labels_path}")
        rois = load_rois_from_labels(labels_path, args.id_col, args.name_col)
    else:
        print("[INFO] No labels provided. Using unique non-zero atlas values as ROI IDs.")
        rois = load_rois_from_atlas(atlas_data_int)

    # Find all z-maps under ale_root
    zmap_name = args.zmap_name
    zmaps = sorted(ale_root.rglob(zmap_name))

    if not zmaps:
        raise FileNotFoundError(f"No z-maps found under {ale_root} matching name '{zmap_name}'")

    print(f"[INFO] Found {len(zmaps)} z-maps named '{zmap_name}' under {ale_root}")

    manifest_rows: List[Dict] = []
    affine_warn = not args.no_affine_warn

    for zmap_path in zmaps:
        run_dir = zmap_path.parent
        rel = run_dir.relative_to(ale_root)
        rel_parts = list(rel.parts)

        run_type, subgroup_col, subgroup_level = detect_run_type(rel_parts)

        out_path = run_dir / out_filename

        if args.skip_existing and out_path.exists():
            print(f"[SKIP] Exists: {out_path}")
            manifest_rows.append(
                {
                    "status": "SKIP_EXISTS",
                    "zmap": str(zmap_path),
                    "run_dir": str(run_dir),
                    "out_csv": str(out_path),
                    "run_type": run_type,
                    "subgroup_col": subgroup_col,
                    "subgroup_level": subgroup_level,
                }
            )
            continue

        print(f"[INFO] Extracting ROI means for: {zmap_path}")
        df_out = extract_means_single(
            zmap_path=zmap_path,
            atlas_path=atlas_path,
            atlas_data=atlas_data_int,
            atlas_affine=atlas_img.affine,
            rois=rois,
            atlas_name=args.atlas_name,
            warn_affine=affine_warn,
        )

        # Add run metadata columns
        df_out.insert(0, "run_dir", str(run_dir))
        df_out.insert(1, "run_type", run_type)
        df_out.insert(2, "subgroup_col", subgroup_col if subgroup_col else "")
        df_out.insert(3, "subgroup_level", subgroup_level if subgroup_level else "")

        out_path.parent.mkdir(parents=True, exist_ok=True)
        df_out.to_csv(out_path, index=False)
        print(f"[OK] Wrote: {out_path}")

        manifest_rows.append(
            {
                "status": "OK",
                "zmap": str(zmap_path),
                "run_dir": str(run_dir),
                "out_csv": str(out_path),
                "run_type": run_type,
                "subgroup_col": subgroup_col,
                "subgroup_level": subgroup_level,
                "n_rois": int(df_out["roi_id"].nunique()),
            }
        )

    # Master manifest
    if args.write_master:
        master_path = ale_root / args.master_name
        pd.DataFrame(manifest_rows).to_csv(master_path, index=False)
        print(f"[OK] Wrote master manifest: {master_path}")


if __name__ == "__main__":
    main()
