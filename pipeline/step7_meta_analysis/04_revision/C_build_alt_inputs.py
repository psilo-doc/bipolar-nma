#!/usr/bin/env python3
"""
Build the alternative merged CSVs for the CT seed-extent sensitivity (R1 M2).

For each alternative seed set (suffix '4mm' and 'parcel'), read the parcellation text outputs of every
<study>_<suffix> folder (lh/rh Yeo7, sub.cortical, lh/rh Glasser), and write a copy of the primary merged CSV in
which the brain columns of the matching CT rows are replaced by the alternative values. Clinical columns and all
non-CT rows are untouched, so C_seed_extent.py --alt-input compares like with like.

Usage (from the package root on the Spark):
  python3 01_scripts/step7_meta_analysis/04_revision/C_build_alt_inputs.py \
      --sca-dir 00_raw_data/SCA_ROIS_sensitivity --primary 03_final_results/merged_zstats_clinical_with_thal.csv \
      --outdir 03_final_results
Writes: merged_zstats_clinical_with_thal_ct4mm.csv, merged_zstats_clinical_with_thal_ctparcel.csv, ct_seed_swap_report.csv
"""
import argparse
from pathlib import Path
import numpy as np, pandas as pd

YEO = ["Visual", "Somatomotor", "DorsalAttention", "VentralAttention", "Limbic", "Control", "Default"]
SUBC = ["L_Thalamus", "L_Caudate", "L_Putamen", "L_Pallidum", "L_Hippocampus", "L_Amygdala",
        "R_Thalamus", "R_Caudate", "R_Putamen", "R_Pallidum", "R_Hippocampus", "R_Amygdala"]
FILES = [("lh.Yeo7stats.txt", [f"L_{x}" for x in YEO]), ("rh.Yeo7stats.txt", [f"R_{x}" for x in YEO]),
         ("sub.cortical.txt", SUBC), ("lh.zstats.txt", [f"L_Region_{i+1}" for i in range(180)]),
         ("rh.zstats.txt", [f"R_Region_{i+1}" for i in range(180)])]
BRAIN = [c for _, cols in FILES for c in cols]


def read_study(folder: Path):
    row = {}
    for fname, cols in FILES:
        f = folder / fname
        vals = [float(x) for x in f.read_text().split()] if f.exists() else []
        if len(vals) != len(cols):
            return None, f"{fname}: {len(vals)} values (expected {len(cols)})"
        row.update(dict(zip(cols, vals)))
    return row, ""


def main(a):
    prim = pd.read_csv(a.primary)
    ids = set(prim["study_id"].astype(str))
    sca = Path(a.sca_dir); out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    report = []
    for suf in ["4mm", "parcel"]:
        alt = prim.copy()
        folders = sorted(p for p in sca.glob(f"*_{suf}") if p.is_dir())
        n_ok = 0
        for p in folders:
            study = p.name[: -len(suf) - 1]
            target = study if study in ids else (study + "_thal" if study + "_thal" in ids else None)
            row, err = read_study(p)
            status = "ok"
            if target is None: status = "no matching row in primary"
            elif row is None: status = err
            else:
                idx = alt.index[alt["study_id"] == target][0]
                for c in BRAIN:
                    if c in alt.columns: alt.at[idx, c] = row[c]
                n_ok += 1
                if target.endswith("_thal"): status = "ok (primary row is the _thal version; alt thalamus from HO-atlas seeds)"
            report.append(dict(suffix=suf, folder=p.name, primary_row=target, status=status))
        alt.to_csv(out / f"merged_zstats_clinical_with_thal_ct{suf}.csv", index=False)
        print(f"[{suf}] {n_ok}/{len(folders)} CT studies swapped -> {out}/merged_zstats_clinical_with_thal_ct{suf}.csv")
    rep = pd.DataFrame(report); rep.to_csv(out / "ct_seed_swap_report.csv", index=False)
    bad = rep[~rep.status.str.startswith("ok")]
    print(bad.to_string(index=False) if len(bad) else "all studies swapped cleanly")
    # quick sanity: mean L_Visual across swapped CT rows, by set
    for suf in ["4mm", "parcel"]:
        d = pd.read_csv(out / f"merged_zstats_clinical_with_thal_ct{suf}.csv")
        rows = rep[(rep.suffix == suf) & rep.status.str.startswith("ok")].primary_row
        print(f"  mean L_Visual over swapped CT rows — primary 8mm: {prim[prim.study_id.isin(rows)].L_Visual.mean():.3f} | {suf}: {d[d.study_id.isin(rows)].L_Visual.mean():.3f}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sca-dir", required=True); ap.add_argument("--primary", required=True); ap.add_argument("--outdir", required=True)
    main(ap.parse_args())
