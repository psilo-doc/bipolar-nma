#!/usr/bin/env python3
"""
Merge z-stats with clinical data.

Usage:
    python merge_zstats_with_clinical.py                # Combined (original behavior)
    python merge_zstats_with_clinical.py --suffix pos   # Positive connectivity
    python merge_zstats_with_clinical.py --suffix neg   # Negative connectivity
    python merge_zstats_with_clinical.py --suffix signed # Signed connectivity
"""
import re
import argparse
import pandas as pd
from pathlib import Path

BASE = Path(__file__).resolve().parents[3]
CLIN = BASE / "00_raw_data" / "literature" / "clinical_data" / "clinical_data_rough_compiled.xlsx"
ROB  = BASE / "00_raw_data" / "literature" / "ROB_data" / "nos_reconciled_final.xlsx"


def norm_id(s):
    if pd.isna(s):
        return s
    s = str(s).strip().lower()
    s = re.sub(r"[\s\-]+", "_", s)
    s = re.sub(r"_+", "_", s)
    return re.sub(r"[_\.\-]+$", "", s)


def main():
    parser = argparse.ArgumentParser(description="Merge z-stats with clinical data")
    parser.add_argument("--suffix", type=str, default="",
                        help="Suffix: 'pos' for positive, 'neg' for negative, empty for combined")
    args = parser.parse_args()

    suffix = args.suffix

    # Determine input/output filenames based on suffix
    if suffix == "pos":
        zstats_file = "sca_parcel_zstats_pos.csv"
        out_file = "merged_zstats_clinical_pos.csv"
    elif suffix == "neg":
        zstats_file = "sca_parcel_zstats_neg.csv"
        out_file = "merged_zstats_clinical_neg.csv"
    elif suffix == "signed":
        zstats_file = "sca_parcel_zstats_signed.csv"
        out_file = "merged_zstats_clinical_signed.csv"
    else:
        zstats_file = "sca_parcel_zstats_combined.csv"
        out_file = "merged_zstats_clinical.csv"

    ZSTATS = BASE / "02_intermediate_data" / zstats_file
    OUT = BASE / "03_final_results" / out_file

    z = pd.read_csv(ZSTATS)
    c = pd.read_excel(CLIN)
    r = pd.read_excel(ROB, usecols=["study_id", "nos_total", "quality"])

    z["_id_orig"] = z["study_id"]
    c["_id_orig"] = c["study_id"]

    z["study_id"] = z["study_id"].map(norm_id)
    c["study_id"] = c["study_id"].map(norm_id)
    r["study_id"] = r["study_id"].map(norm_id)

    merged = pd.merge(z, c, on="study_id", how="inner")
    merged = pd.merge(merged, r, on="study_id", how="left")
    OUT.parent.mkdir(exist_ok=True)
    merged.to_csv(OUT, index=False)

    rob_matched = merged["nos_total"].notna().sum()
    print(f"[OK] merged → {OUT}")
    print(f"Z-stats studies: {len(z)}")
    print(f"Clinical studies: {len(c)}")
    print(f"ROB studies:      {len(r)}")
    print(f"Merged studies:   {len(merged)} ({rob_matched} with ROB data)")


if __name__ == "__main__":
    main()
