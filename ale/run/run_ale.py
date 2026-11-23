#!/usr/bin/env python3
"""
Optimized Parallel ALE Meta-analysis (NiMARE 0.2.2)
For 20-core ARM Spark workstation with CUDA GPU.
Uses 16 CPU cores, avoids MKL/OMP oversubscription,
and saves correct NiMARE ALE + FWE maps.
"""

import os
import argparse
import pandas as pd
from pathlib import Path

from joblib import parallel_backend

from nimare.dataset import Dataset
from nimare.meta import ALE
from nimare.correct import FWECorrector

# ------------------------------------------------------
# Optimal parallelization settings for ARM CPU
# ------------------------------------------------------
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMEXPR_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"


# ------------------------------------------------------
# Build NiMARE Dataset (sample_sizes inside metadata)
# ------------------------------------------------------
def build_dataset(df):
    coords_dict = {}

    for sid, subdf in df.groupby("study_id"):
        sample_size = int(subdf["sample_size"].iloc[0])

        coords_dict[sid] = {
            "contrasts": {
                "1": {
                    "coords": {
                        # NiMARE internally uses mni152_2mm
                        "space": "mni152_2mm",
                        "x": subdf["x"].astype(float).tolist(),
                        "y": subdf["y"].astype(float).tolist(),
                        "z": subdf["z"].astype(float).tolist(),
                    },
                    "metadata": {
                        # NiMARE ALE requires THIS EXACT KEY + list format
                        "sample_sizes": [sample_size]
                    },
                }
            }
        }

    return Dataset(coords_dict)


# ------------------------------------------------------
# Main ALE pipeline
# ------------------------------------------------------
def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--outdir", required=True)
    args = parser.parse_args()

    input_csv = Path(args.input)
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    print(f"[INFO] Loading CSV: {input_csv}")
    df = pd.read_csv(input_csv)

    # Ensure numeric
    df["x"] = df["x"].astype(float)
    df["y"] = df["y"].astype(float)
    df["z"] = df["z"].astype(float)
    df["sample_size"] = df["sample_size"].astype(int)

    required = ["study_id", "x", "y", "z", "sample_size"]
    if not set(required).issubset(df.columns):
        raise ValueError(f"CSV must include: {required}")

    print("[INFO] Building NiMARE Dataset...")
    dataset = build_dataset(df)
    print(f"[INFO] Dataset contains {len(dataset.images)} studies")

    # --------------------------------------------------
    # Run ALE (parallel)
    # --------------------------------------------------
    print("[INFO] Running ALE using 16 cores (parallel)...")
    ale = ALE(n_cores=16)
    with parallel_backend("loky"):
        ale_results = ale.fit(dataset)

    # Save ALE maps (stat, p, z)
    stat_map = outdir / "ale_stat_map.nii.gz"
    ale_results.get_map("stat").to_filename(stat_map)
    print(f"[OK] ALE 'stat' map saved → {stat_map}")

    p_map = outdir / "ale_pmap.nii.gz"
    ale_results.get_map("p").to_filename(p_map)
    print(f"[OK] ALE 'p' map saved → {p_map}")

    z_map = outdir / "ale_zmap.nii.gz"
    ale_results.get_map("z").to_filename(z_map)
    print(f"[OK] ALE 'z' map saved → {z_map}")

    # --------------------------------------------------
    # FWE correction
    # --------------------------------------------------
    print("[INFO] Running voxel-level FWE correction (5000 iters, 16 cores)...")

    corrector = FWECorrector(
        method="montecarlo",
        n_iters=5000,
        n_cores=16
    )

    with parallel_backend("loky"):
        corr_results = corrector.transform(ale_results)

    # --------------------------------------------------
    # Save correct FWE maps (based on printed keys)
    # These keys came directly from your NiMARE installation:
    #   'z_level-voxel_corr-FWE_method-montecarlo'
    #   'logp_level-voxel_corr-FWE_method-montecarlo'
    # --------------------------------------------------

    fwe_z_path = outdir / "ale_zmap_voxel_fwe.nii.gz"
    corr_results.get_map("z_level-voxel_corr-FWE_method-montecarlo").to_filename(fwe_z_path)
    print(f"[OK] FWE-corrected voxel-level Z map saved → {fwe_z_path}")

    fwe_logp_path = outdir / "ale_logpmap_voxel_fwe.nii.gz"
    corr_results.get_map("logp_level-voxel_corr-FWE_method-montecarlo").to_filename(fwe_logp_path)
    print(f"[OK] FWE-corrected voxel-level -log(p) map saved → {fwe_logp_path}")

    print("\n==============================")
    print("   PARALLEL ALE COMPLETE")
    print("==============================\n")


if __name__ == "__main__":
    main()
