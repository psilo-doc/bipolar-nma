#!/usr/bin/env python3
"""
Extract parcel z-stats from thalamus _thal study directories only.
Excludes Hajek_2014_thal.

Usage:
    python extract_parcel_zstats_thal.py                   # Combined (absolute)
    python extract_parcel_zstats_thal.py --suffix _pos     # Positive connectivity
    python extract_parcel_zstats_thal.py --suffix _neg     # Negative connectivity
    python extract_parcel_zstats_thal.py --suffix _signed  # Signed connectivity
"""
import os
import argparse
import pandas as pd
import numpy as np
from pathlib import Path

# Path to SCA_ROIS
base_dir = Path(__file__).resolve().parents[3] / "00_raw_data" / "SCA_ROIS"

# Only these thalamus studies (Hajek_2014_thal excluded)
THAL_STUDIES = [
    "Adler_2007_thal",
    "Haldane_2008_thal",
    "Lee_2020_thal",
    "Li_2023_thal",
    "Lochhead_2004_optimized_thal",
    "rimol_2010_thal",
    "Rossi_2013_thal",
    "Sani_2016_thal",
    "Song_2020_thal",
]

yeo7_labels = ["Visual", "Somatomotor", "DorsalAttention",
               "VentralAttention", "Limbic", "Control", "Default"]
yeo_lh_labels = [f"L_{x}" for x in yeo7_labels]
yeo_rh_labels = [f"R_{x}" for x in yeo7_labels]

subcortical_labels = [
    "L_Thalamus", "L_Caudate", "L_Putamen", "L_Pallidum",
    "L_Hippocampus", "L_Amygdala",
    "R_Thalamus", "R_Caudate", "R_Putamen", "R_Pallidum",
    "R_Hippocampus", "R_Amygdala"
]

glasser_lh_labels = [f"L_Region_{i+1}" for i in range(180)]
glasser_rh_labels = [f"R_Region_{i+1}" for i in range(180)]

columns = yeo_lh_labels + yeo_rh_labels + subcortical_labels + glasser_lh_labels + glasser_rh_labels


def extract_zstats(suffix: str = "") -> pd.DataFrame:
    all_data = []

    file_patterns = [
        (f"lh.Yeo7stats{suffix}.txt", 7),
        (f"rh.Yeo7stats{suffix}.txt", 7),
        (f"sub.cortical{suffix}.txt", 12),
        (f"lh.zstats{suffix}.txt", 180),
        (f"rh.zstats{suffix}.txt", 180),
    ]

    for study in sorted(THAL_STUDIES):
        study_path = base_dir / study
        if not study_path.is_dir():
            print(f"[WARN] Directory not found: {study_path}")
            continue

        row = []
        for fname, n_expected in file_patterns:
            fpath = study_path / fname
            if fpath.exists():
                try:
                    values = [float(x) for x in fpath.read_text().split()]
                    if len(values) != n_expected:
                        print(f"[WARN] {study}/{fname}: {len(values)} vals, expected {n_expected}")
                        values = [np.nan] * n_expected
                except:
                    values = [np.nan] * n_expected
            else:
                values = [np.nan] * n_expected
            row.extend(values)

        all_data.append([study] + row)

    return pd.DataFrame(all_data, columns=["study_id"] + columns)


def main():
    parser = argparse.ArgumentParser(description="Extract parcel z-stats from thalamus studies")
    parser.add_argument("--suffix", type=str, default="",
                        help="File suffix: '_pos' for positive, '_neg' for negative, empty for combined")
    args = parser.parse_args()

    suffix = args.suffix
    df = extract_zstats(suffix)

    if suffix == "_pos":
        out_name = "sca_parcel_zstats_thal_pos.csv"
    elif suffix == "_neg":
        out_name = "sca_parcel_zstats_thal_neg.csv"
    elif suffix == "_signed":
        out_name = "sca_parcel_zstats_thal_signed.csv"
    else:
        out_name = "sca_parcel_zstats_thal_combined.csv"

    out_path = Path(__file__).resolve().parents[3] / "02_intermediate_data" / out_name
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, index=False)

    print(f"Saved z-stats -> {out_path}")
    print(f"Total studies: {len(df)}")
    print(f"Columns: {len(df.columns)}")

    brain_cols = [c for c in df.columns if c != "study_id"][:5]
    for col in brain_cols:
        n_valid = df[col].notna().sum()
        print(f"  {col}: {n_valid}/{len(df)} valid values")


if __name__ == "__main__":
    main()
