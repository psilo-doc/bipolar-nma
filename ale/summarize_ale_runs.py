#!/usr/bin/env python3
"""
Summarize ALE overall + subgroup runs across multiple ale_results_* folders.

Scans for:
- run_summary.csv
- ale_zmap.nii.gz
- ale_zmap_voxel_fwe.nii.gz (optional)
- ale_logpmap_voxel_fwe.nii.gz (optional)
- ale_zmap_cluster_fwe_size.nii.gz (optional)
- ale_zmap_cluster_fwe_mass.nii.gz (optional)

Outputs a single CSV with per-run metrics:
- n_studies, n_foci (from run_summary when present)
- max z (uncorrected, voxel-FWE, cluster-FWE)
- # voxels with any FWE signal
- # voxels p<0.05 (voxel-FWE) using logp > 1.30103 (if logp map present)
- # voxels p<0.05 (cluster-FWE size and mass)

Usage:
  python summarize_ale_runs.py \
    --root /path/to/bipolar_ALE \
    --pattern "ale_results_*" \
    --out ale_all_runs_summary.csv
"""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
import nibabel as nib


P05_LOGP = -np.log10(0.05)  # 1.30103...


def safe_load_map(path: Path):
    img = nib.load(str(path))
    data = np.asanyarray(img.dataobj, dtype=np.float32)
    data = np.nan_to_num(data, nan=0.0, posinf=0.0, neginf=0.0)
    return data


def infer_run_metadata(run_dir: Path, root_dir: Path):
    rel = run_dir.relative_to(root_dir)
    parts = rel.parts
    if len(parts) >= 1 and parts[0] == "overall":
        return ("overall", "", "")
    if len(parts) >= 2:
        return ("subgroup", parts[0], parts[1])
    return ("unknown", "", "")


def main():
    # Determine default root: parent of script directory
    script_dir = Path(__file__).resolve().parent
    default_root = script_dir.parent

    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(default_root), help="Project root containing ale_results_* dirs.")
    ap.add_argument("--pattern", default="ale_results_*", help="Glob pattern for ALE output roots.")
    ap.add_argument("--out", default="ale_all_runs_summary.csv", help="Output CSV filename (written under --root).")
    ap.add_argument("--require-fwe", action="store_true", help="If set, only include runs with FWE z-map present.")
    args = ap.parse_args()

    root = Path(args.root).expanduser().resolve()
    out_path = root / args.out

    ale_roots = sorted(root.glob(args.pattern))
    if not ale_roots:
        raise FileNotFoundError(f"No ALE roots matched: {root}/{args.pattern}")

    rows = []

    for ale_root in ale_roots:
        if not ale_root.is_dir():
            continue

        # Find all run directories by locating uncorrected z-maps (most inclusive)
        z_unc_maps = sorted(ale_root.rglob("ale_zmap.nii.gz"))
        # If none, fall back to FWE z-maps
        if not z_unc_maps:
            z_unc_maps = sorted(ale_root.rglob("ale_zmap_voxel_fwe.nii.gz"))

        for zmap_path in z_unc_maps:
            run_dir = zmap_path.parent

            run_summary = run_dir / "run_summary.csv"
            n_studies = np.nan
            n_foci = np.nan
            n_iters = np.nan
            n_cores = np.nan
            if run_summary.exists():
                rs = pd.read_csv(run_summary).iloc[0]
                n_studies = int(rs.get("n_studies", np.nan))
                n_foci = int(rs.get("n_foci", np.nan))
                n_iters = int(rs.get("n_iters", np.nan))
                n_cores = int(rs.get("n_cores", np.nan))

            # Uncorrected z
            max_z_unc = np.nan
            z_unc_file = run_dir / "ale_zmap.nii.gz"
            if z_unc_file.exists():
                z_unc = safe_load_map(z_unc_file)
                max_z_unc = float(np.max(z_unc))

            # FWE z
            z_fwe_file = run_dir / "ale_zmap_voxel_fwe.nii.gz"
            has_fwe = z_fwe_file.exists()
            if args.require_fwe and not has_fwe:
                continue

            max_z_fwe = np.nan
            n_vox_fwe_nonzero = np.nan
            if has_fwe:
                z_fwe = safe_load_map(z_fwe_file)
                max_z_fwe = float(np.max(z_fwe))
                n_vox_fwe_nonzero = int(np.sum(z_fwe != 0))

            # FWE logp (best for p<0.05)
            logp_file = run_dir / "ale_logpmap_voxel_fwe.nii.gz"
            has_logp = logp_file.exists()
            n_vox_p05_fwe = np.nan
            max_logp_fwe = np.nan
            if has_logp:
                logp = safe_load_map(logp_file)
                max_logp_fwe = float(np.max(logp))
                n_vox_p05_fwe = int(np.sum(logp > P05_LOGP))

            # Cluster-level FWE (size-based)
            z_cluster_size_file = run_dir / "ale_zmap_cluster_fwe_size.nii.gz"
            logp_cluster_size_file = run_dir / "ale_logpmap_cluster_fwe_size.nii.gz"
            has_cluster_size = z_cluster_size_file.exists()
            max_z_cluster_size = np.nan
            n_vox_cluster_size_nonzero = np.nan
            n_vox_p05_cluster_size = np.nan
            max_logp_cluster_size = np.nan
            if has_cluster_size:
                z_cluster_size = safe_load_map(z_cluster_size_file)
                max_z_cluster_size = float(np.max(z_cluster_size))
                n_vox_cluster_size_nonzero = int(np.sum(z_cluster_size != 0))
                if logp_cluster_size_file.exists():
                    logp_cluster_size = safe_load_map(logp_cluster_size_file)
                    max_logp_cluster_size = float(np.max(logp_cluster_size))
                    n_vox_p05_cluster_size = int(np.sum(logp_cluster_size > P05_LOGP))

            # Cluster-level FWE (mass-based)
            z_cluster_mass_file = run_dir / "ale_zmap_cluster_fwe_mass.nii.gz"
            logp_cluster_mass_file = run_dir / "ale_logpmap_cluster_fwe_mass.nii.gz"
            has_cluster_mass = z_cluster_mass_file.exists()
            max_z_cluster_mass = np.nan
            n_vox_cluster_mass_nonzero = np.nan
            n_vox_p05_cluster_mass = np.nan
            max_logp_cluster_mass = np.nan
            if has_cluster_mass:
                z_cluster_mass = safe_load_map(z_cluster_mass_file)
                max_z_cluster_mass = float(np.max(z_cluster_mass))
                n_vox_cluster_mass_nonzero = int(np.sum(z_cluster_mass != 0))
                if logp_cluster_mass_file.exists():
                    logp_cluster_mass = safe_load_map(logp_cluster_mass_file)
                    max_logp_cluster_mass = float(np.max(logp_cluster_mass))
                    n_vox_p05_cluster_mass = int(np.sum(logp_cluster_mass > P05_LOGP))

            run_type, subgroup_col, subgroup_level = infer_run_metadata(run_dir, ale_root)

            rows.append({
                "ale_root": str(ale_root),
                "run_dir": str(run_dir),
                "run_type": run_type,
                "subgroup_col": subgroup_col,
                "subgroup_level": subgroup_level,
                "n_studies": n_studies,
                "n_foci": n_foci,
                "n_iters": n_iters,
                "n_cores": n_cores,
                "has_unc_z": z_unc_file.exists(),
                "max_z_unc": max_z_unc,
                "has_fwe_z": has_fwe,
                "max_z_fwe": max_z_fwe,
                "n_vox_fwe_nonzero": n_vox_fwe_nonzero,
                "has_fwe_logp": has_logp,
                "max_logp_fwe": max_logp_fwe,
                "n_vox_p05_fwe": n_vox_p05_fwe,
                "has_cluster_size": has_cluster_size,
                "max_z_cluster_size": max_z_cluster_size,
                "n_vox_cluster_size_nonzero": n_vox_cluster_size_nonzero,
                "max_logp_cluster_size": max_logp_cluster_size,
                "n_vox_p05_cluster_size": n_vox_p05_cluster_size,
                "has_cluster_mass": has_cluster_mass,
                "max_z_cluster_mass": max_z_cluster_mass,
                "n_vox_cluster_mass_nonzero": n_vox_cluster_mass_nonzero,
                "max_logp_cluster_mass": max_logp_cluster_mass,
                "n_vox_p05_cluster_mass": n_vox_p05_cluster_mass,
            })

    df = pd.DataFrame(rows)

    # Helpful ordering: biggest evidence of convergence first
    # Prioritize cluster-level (most common in papers), then voxel-level
    sort_cols = []
    if "n_vox_p05_cluster_size" in df.columns:
        sort_cols.append("n_vox_p05_cluster_size")
    if "n_vox_p05_fwe" in df.columns:
        sort_cols.append("n_vox_p05_fwe")
    sort_cols += ["max_logp_cluster_size", "max_logp_fwe", "max_z_cluster_size", "max_z_fwe", "max_z_unc"]
    df = df.sort_values(by=[c for c in sort_cols if c in df.columns], ascending=False)

    df.to_csv(out_path, index=False)
    print(f"[OK] Wrote summary: {out_path}  (rows={len(df)})")


if __name__ == "__main__":
    main()
