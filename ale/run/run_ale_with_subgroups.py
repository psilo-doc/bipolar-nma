#!/usr/bin/env python3
"""
Run ALE overall + subgroup ALEs from one long-format coordinate CSV.

- Overall ALE: all studies (or optionally main_analysis==1)
- Subgroup ALEs: loop over a specified subgroup column (e.g., _PredMoodGroup)
- Optional: use subtype_analysis==1 for BD subtype-only analyses

Outputs:
  <outdir>/overall/...
  <outdir>/<subgroup_col>/<level>/...

Designed for NiMARE 0.2.2+
"""

import os
# Set BEFORE imports to avoid thread oversubscription
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import sys
import argparse
from pathlib import Path

import pandas as pd
import numpy as np
SEED = 42
from joblib import parallel_backend

import nimare
from nimare.dataset import Dataset
from nimare.meta import ALE
from nimare.correct import FWECorrector


def build_dataset(df: pd.DataFrame) -> Dataset:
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


def run_one_ale(df: pd.DataFrame, outdir: Path, n_cores: int, n_iters: int) -> None:
    outdir.mkdir(parents=True, exist_ok=True)

    dataset = build_dataset(df)
    n_studies = len(dataset.ids)

    print(f"[INFO] Running ALE in: {outdir}")
    print(f"[INFO] Studies: {df['study_id'].nunique()} | Foci: {len(df)} | NiMARE IDs: {n_studies}")

    # Run ALE
    np.random.seed(SEED)
    ale = ALE(n_cores=n_cores)
    with parallel_backend("loky"):
        ale_results = ale.fit(dataset)

    # Save uncorrected maps
    ale_results.get_map("stat").to_filename(outdir / "ale_stat_map.nii.gz")
    ale_results.get_map("p").to_filename(outdir / "ale_pmap.nii.gz")
    ale_results.get_map("z").to_filename(outdir / "ale_zmap.nii.gz")

    # FWE correction (Monte Carlo) - voxel-level
    corrector_voxel = FWECorrector(method="montecarlo", n_iters=n_iters, n_cores=n_cores)
    with parallel_backend("loky"):
        corr_results_voxel = corrector_voxel.transform(ale_results)

    # FWE correction (Monte Carlo) - cluster-level with cluster-forming threshold
    corrector_cluster = FWECorrector(
        method="montecarlo",
        n_iters=n_iters,
        n_cores=n_cores,
        voxel_thresh=0.001  # cluster-forming threshold p < 0.001
    )
    with parallel_backend("loky"):
        corr_results_cluster = corrector_cluster.transform(ale_results)

    # Voxel-level FWE
    corr_results_voxel.get_map("z_level-voxel_corr-FWE_method-montecarlo").to_filename(
        outdir / "ale_zmap_voxel_fwe.nii.gz"
    )
    corr_results_voxel.get_map("logp_level-voxel_corr-FWE_method-montecarlo").to_filename(
        outdir / "ale_logpmap_voxel_fwe.nii.gz"
    )

    # Cluster-level FWE (primary result for most papers)
    # NiMARE generates two types: cluster-size and cluster-mass
    # Cluster-size (extent-based): most commonly reported
    corr_results_cluster.get_map("z_desc-size_level-cluster_corr-FWE_method-montecarlo").to_filename(
        outdir / "ale_zmap_cluster_fwe_size.nii.gz"
    )
    corr_results_cluster.get_map("logp_desc-size_level-cluster_corr-FWE_method-montecarlo").to_filename(
        outdir / "ale_logpmap_cluster_fwe_size.nii.gz"
    )

    # Cluster-mass (sum of stats): alternative cluster-level inference
    corr_results_cluster.get_map("z_desc-mass_level-cluster_corr-FWE_method-montecarlo").to_filename(
        outdir / "ale_zmap_cluster_fwe_mass.nii.gz"
    )
    corr_results_cluster.get_map("logp_desc-mass_level-cluster_corr-FWE_method-montecarlo").to_filename(
        outdir / "ale_logpmap_cluster_fwe_mass.nii.gz"
    )

    # Save coordinates used (for reproducibility)
    df[["study_id", "x", "y", "z", "sample_size"]].to_csv(
        outdir / "coordinates_used.csv", index=False
    )

    # Save run summary with versions
    pd.DataFrame([{
        "n_studies": int(df["study_id"].nunique()),
        "n_foci": int(len(df)),
        "n_iters": int(n_iters),
        "seed": SEED,
        "n_cores": int(n_cores),
        "nimare_version": nimare.__version__,
        "python_version": sys.version.split()[0],
        "correction_method": "montecarlo_fwe",
    }]).to_csv(outdir / "run_summary.csv", index=False)

    print(f"[OK] Finished ALE → {outdir}")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--input", required=True, help="Long-format coordinates CSV.")
    p.add_argument("--outdir", required=True, help="Output root directory.")
    p.add_argument("--n-cores", type=int, default=16)
    p.add_argument("--n-iters", type=int, default=10000,
                   help="Monte Carlo iterations (10000 recommended).")

    # Filtering flags
    p.add_argument("--use-main-only", action="store_true",
                   help="Only include rows where main_analysis==1.")
    p.add_argument("--use-subtype-only", action="store_true",
                   help="Only include rows where subtype_analysis==1.")

    # Subgrouping
    p.add_argument("--subgroup-col", default=None,
                   help="Column to subgroup by.")
    p.add_argument("--min-studies", type=int, default=17,
                   help="Minimum studies for subgroup ALE (17+ recommended).")

    args = p.parse_args()

    in_path = Path(args.input)
    out_root = Path(args.outdir)
    out_root.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(in_path)

    # Basic requirements
    required = {"study_id", "x", "y", "z", "sample_size"}
    missing = sorted(list(required - set(df.columns)))
    if missing:
        raise ValueError(f"Missing required columns: {missing}")

    # Ensure numeric
    for c in ["x", "y", "z"]:
        df[c] = pd.to_numeric(df[c], errors="coerce")
    df["sample_size"] = pd.to_numeric(df["sample_size"], errors="coerce").astype("Int64")

    df = df.dropna(subset=["study_id", "x", "y", "z", "sample_size"]).copy()
    df["study_id"] = df["study_id"].astype(str)
    df["sample_size"] = df["sample_size"].astype(int)

    # Apply inclusion flags
    if args.use_main_only:
        if "main_analysis" not in df.columns:
            raise ValueError("--use-main-only requires 'main_analysis' column.")
        df = df[pd.to_numeric(df["main_analysis"], errors="coerce").fillna(0).astype(int).eq(1)].copy()

    if args.use_subtype_only:
        if "subtype_analysis" not in df.columns:
            raise ValueError("--use-subtype-only requires 'subtype_analysis' column.")
        df = df[pd.to_numeric(df["subtype_analysis"], errors="coerce").fillna(0).astype(int).eq(1)].copy()

    # 1) Overall ALE
    run_one_ale(df, out_root / "overall", args.n_cores, args.n_iters)

    # 2) Subgroup ALEs
    if args.subgroup_col:
        col = args.subgroup_col
        if col not in df.columns:
            raise ValueError(f"subgroup-col '{col}' not found.")

        subgroup_root = out_root / col
        subgroup_root.mkdir(parents=True, exist_ok=True)

        levels = sorted(pd.Series(df[col]).dropna().unique().tolist())
        print(f"[INFO] Subgroup '{col}' levels: {levels}")

        for lv in levels:
            sub = df[df[col] == lv].copy()
            n_studies = sub["study_id"].nunique()
            if n_studies < args.min_studies:
                print(f"[SKIP] {col}={lv}: {n_studies} studies (<{args.min_studies})")
                continue

            safe_lv = str(lv).replace("/", "_").replace(" ", "_")
            run_one_ale(sub, subgroup_root / safe_lv, args.n_cores, args.n_iters)


if __name__ == "__main__":
    main()