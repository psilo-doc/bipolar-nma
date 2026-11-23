#!/usr/bin/env python3
"""
Extract parcel z-stats from ALL studies, but replacing original studies
with their _thal versions where available. Excludes Hajek_2014.

This produces the full dataset with thalamus-inclusive coordinate masks
swapped in for the 7 re-run studies.

Usage:
    python extract_parcel_zstats_with_thal.py                   # Combined (absolute)
    python extract_parcel_zstats_with_thal.py --suffix _pos     # Positive connectivity
    python extract_parcel_zstats_with_thal.py --suffix _neg     # Negative connectivity
    python extract_parcel_zstats_with_thal.py --suffix _signed  # Signed connectivity
"""
import os
import argparse
import pandas as pd
import numpy as np
from pathlib import Path

base_dir = Path(os.environ.get("SCA_ROIS_DIR", Path(__file__).resolve().parents[3] / "00_raw_data" / "SCA_ROIS"))
OUT_DIR = Path(os.environ.get("ZSTATS_OUT_DIR", Path(__file__).resolve().parents[3] / "02_intermediate_data"))
SUBCORT_FILE = os.environ.get("SUBCORT_FILE", "sub.cortical")

# Original studies replaced by _thal versions
REPLACED_ORIGINALS = {
    "Adler_2007", "Haldane_2008", "Lee_2020",
    "Lochhead_2004_optimized", "Rossi_2013", "Sani_2016", "Song_2020",
    "Li_2023", "rimol_2010",
}
# Excluded entirely
EXCLUDED = {
    "Hajek_2014", "Hajek_2014_thal", "Adler_2005_qc", "Begemann_2021_qc",
    # Overlapping-sample exclusions
    "Begemann_2021",        # Same Utrecht cohort as Abramovic_2016
    "Cui_2011",             # Same sample as Li_2011
    "Oertel-Knochel_2015",  # Overlap with Knochel_2016
    "Lyoo_2006",            # 56% patient reuse from Lyoo_2004
    "Maggioni_2017",        # 76% overlap with Poletti_2016
    "Niu_2017",             # Overlap with Chen_2018
    "Hartberg_2011",        # Subset of Rimol_2010
    "Gao_2013",             # Subset of Gao_2021 and Xiao_2020
    # Duplicate-sample folders never part of the analysis (made explicit at dataset v2, Nov 2026)
    "Zak_2019", "Duo_2022",
    # Extraction audit, Nov 2026 (dataset v2): whole-brain rule — results from a priori ROI / small-volume analyses only
    "Foland_Ross_2011",                 # permutation tests within two a priori ROIs (PFC, ACC)
    "de_Azevedo_Marques_Perico_2011",   # AAL-mask small-volume correction; whole-brain comparison null
    "Oertel-Knochel_2014",              # VBM restricted to fMRI-derived ROI masks
    "Nugent_2006_Medicated",            # a priori ROI criterion; post hoc whole-brain null after correction
    "Nugent_2006_Nonmedicated",         # as above
    "Ohi_2022",                         # discriminant-function features; no corrected BD-vs-HC region comparison
}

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
        (f"{SUBCORT_FILE}{suffix}.txt", 12),   # SUBCORT_FILE=sub.cortical_HO reads the Harvard-Oxford read-out directly (dataset v2); default = old file, corrected afterwards by fix_subcortical_columns_HO.py
        (f"lh.zstats{suffix}.txt", 180),
        (f"rh.zstats{suffix}.txt", 180),
    ]

    for study in sorted(os.listdir(base_dir)):
        study_path = base_dir / study
        if not study_path.is_dir():
            continue

        # Skip excluded studies
        if study in EXCLUDED:
            continue

        # Skip originals that have been replaced by _thal versions
        if study in REPLACED_ORIGINALS:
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
    parser = argparse.ArgumentParser(description="Extract parcel z-stats (with thal replacements)")
    parser.add_argument("--suffix", type=str, default="",
                        help="File suffix: '_pos' for positive, '_neg' for negative, empty for combined")
    args = parser.parse_args()

    suffix = args.suffix
    df = extract_zstats(suffix)

    if suffix == "_pos":
        out_name = "sca_parcel_zstats_with_thal_pos.csv"
    elif suffix == "_neg":
        out_name = "sca_parcel_zstats_with_thal_neg.csv"
    elif suffix == "_signed":
        out_name = "sca_parcel_zstats_with_thal_signed.csv"
    else:
        out_name = "sca_parcel_zstats_with_thal_combined.csv"

    out_path = OUT_DIR / out_name
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, index=False)

    thal_studies = [s for s in df["study_id"] if s.endswith("_thal")]
    print(f"Saved z-stats -> {out_path}")
    print(f"Total studies: {len(df)}")
    print(f"  _thal replacements: {len(thal_studies)}")
    print(f"  Other studies: {len(df) - len(thal_studies)}")
    print(f"Columns: {len(df.columns)}")

    brain_cols = [c for c in df.columns if c != "study_id"][:5]
    for col in brain_cols:
        n_valid = df[col].notna().sum()
        print(f"  {col}: {n_valid}/{len(df)} valid values")


if __name__ == "__main__":
    main()
