#!/usr/bin/env python3
"""
Merge z-stats (with thal replacements) with clinical data.

Strips _thal suffix when matching to clinical/ROB data,
preserves _thal suffix in output study IDs.

Usage:
    python merge_zstats_with_clinical_with_thal.py                # Combined
    python merge_zstats_with_clinical_with_thal.py --suffix pos   # Positive
    python merge_zstats_with_clinical_with_thal.py --suffix neg   # Negative
    python merge_zstats_with_clinical_with_thal.py --suffix signed # Signed
"""
import re
import argparse
import pandas as pd
from pathlib import Path

BASE = Path(__file__).resolve().parents[3]
CLIN = BASE / "00_raw_data" / "literature" / "clinical_data" / "clinical_data_rough_compiled.xlsx"
ROB  = BASE / "00_raw_data" / "literature" / "ROB_data" / "nos_reconciled_final.xlsx"


def norm_id(s):
    """Normalize study ID, stripping _thal suffix for matching."""
    if pd.isna(s):
        return s
    s = str(s).strip().lower()
    s = re.sub(r"_thal$", "", s)
    s = re.sub(r"[\s\-]+", "_", s)
    s = re.sub(r"_+", "_", s)
    return re.sub(r"[_\.\-]+$", "", s)


def norm_id_clinical(s):
    """Normalize clinical/ROB study ID (no _thal stripping)."""
    if pd.isna(s):
        return s
    s = str(s).strip().lower()
    s = re.sub(r"[\s\-]+", "_", s)
    s = re.sub(r"_+", "_", s)
    return re.sub(r"[_\.\-]+$", "", s)


def main():
    parser = argparse.ArgumentParser(description="Merge z-stats (with thal) with clinical data")
    parser.add_argument("--suffix", type=str, default="",
                        help="Suffix: 'pos', 'neg', 'signed', or empty for combined")
    args = parser.parse_args()

    suffix = args.suffix

    if suffix == "pos":
        zstats_file = "sca_parcel_zstats_with_thal_pos.csv"
        out_file = "merged_zstats_clinical_with_thal_pos.csv"
    elif suffix == "neg":
        zstats_file = "sca_parcel_zstats_with_thal_neg.csv"
        out_file = "merged_zstats_clinical_with_thal_neg.csv"
    elif suffix == "signed":
        zstats_file = "sca_parcel_zstats_with_thal_signed.csv"
        out_file = "merged_zstats_clinical_with_thal_signed.csv"
    else:
        zstats_file = "sca_parcel_zstats_with_thal_combined.csv"
        out_file = "merged_zstats_clinical_with_thal.csv"

    ZSTATS = BASE / "02_intermediate_data" / zstats_file
    OUT = BASE / "03_final_results" / out_file

    z = pd.read_csv(ZSTATS)
    c = pd.read_excel(CLIN)
    r = pd.read_excel(ROB, usecols=["study_id", "nos_total", "quality"])

    z["_id_orig"] = z["study_id"]
    c["_id_orig"] = c["study_id"]

    z["_merge_id"] = z["study_id"].map(norm_id)
    c["_merge_id"] = c["study_id"].map(norm_id_clinical)
    r["_merge_id"] = r["study_id"].map(norm_id_clinical)

    merged = pd.merge(z, c, on="_merge_id", how="inner", suffixes=("", "_clin"))
    merged = pd.merge(merged, r, on="_merge_id", how="left", suffixes=("", "_rob"))

    # Use the original study_id (with _thal where applicable)
    merged["study_id"] = merged["_id_orig"]
    drop_cols = ["_merge_id", "_id_orig", "_id_orig_clin", "study_id_clin", "study_id_rob"]
    merged.drop(columns=[c for c in drop_cols if c in merged.columns], inplace=True)

    OUT.parent.mkdir(exist_ok=True)
    merged.to_csv(OUT, index=False)

    rob_matched = merged["nos_total"].notna().sum()
    thal_studies = [s for s in merged["study_id"] if "_thal" in str(s)]
    print(f"[OK] merged -> {OUT}")
    print(f"Z-stats studies: {len(z)}")
    print(f"Clinical studies: {len(c)}")
    print(f"ROB studies:      {len(r)}")
    print(f"Merged studies:   {len(merged)} ({rob_matched} with ROB data)")
    print(f"  _thal replacements: {len(thal_studies)}")
    print(f"  Other studies: {len(merged) - len(thal_studies)}")


if __name__ == "__main__":
    main()
