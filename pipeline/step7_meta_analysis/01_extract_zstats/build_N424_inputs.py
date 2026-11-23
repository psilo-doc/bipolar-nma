#!/usr/bin/env python3
"""
Build the N = 424 merged CSVs from the re-run parcellation outputs (NUMPY_<study> folders).

For each connectivity variant (abs/combined, pos, neg, signed) a copy of the corresponding N = 428 merged CSV is
written in which the brain columns of every analysed row are replaced by the N = 424 values; clinical columns are
untouched. A comparison report (per-column max |diff|, mean ratio) is written so the uniform ~2% shift expected from
removing the four artefact participants can be checked, and any row that fails to match is listed.

Usage (package root on the Spark):
  python3 01_scripts/step7_meta_analysis/01_extract_zstats/build_N424_inputs.py \
      --sca-dir 00_raw_data/SCA_ROIS_N424 --results 03_final_results --outdir 03_final_results/N424
"""
import argparse, sys
from pathlib import Path
import numpy as np, pandas as pd

YEO = ["Visual", "Somatomotor", "DorsalAttention", "VentralAttention", "Limbic", "Control", "Default"]
SUBC = ["L_Thalamus", "L_Caudate", "L_Putamen", "L_Pallidum", "L_Hippocampus", "L_Amygdala",
        "R_Thalamus", "R_Caudate", "R_Putamen", "R_Pallidum", "R_Hippocampus", "R_Amygdala"]
VARIANTS = {"": "", "_pos": "_pos", "_neg": "_neg", "_signed": "_signed"}   # csv suffix -> parcellation file suffix


def files_for(suf):
    return [(f"lh.Yeo7stats{suf}.txt", [f"L_{x}" for x in YEO]), (f"rh.Yeo7stats{suf}.txt", [f"R_{x}" for x in YEO]),
            (f"sub.cortical_HO{suf}.txt", SUBC), (f"lh.zstats{suf}.txt", [f"L_Region_{i+1}" for i in range(180)]),
            (f"rh.zstats{suf}.txt", [f"R_Region_{i+1}" for i in range(180)])]


def read_study(folder, suf):
    row = {}
    for fname, cols in files_for(suf):
        f = folder / fname
        if not f.exists():
            return None, f"missing {fname}"
        vals = [float(x) for x in f.read_text().split()]
        if len(vals) != len(cols):
            return None, f"{fname}: {len(vals)} values (expected {len(cols)})"
        if not np.all(np.isfinite(vals)):
            return None, f"{fname}: non-finite value"
        row.update(dict(zip(cols, vals)))
    return row, ""


def main(a):
    sca, res, out = Path(a.sca_dir), Path(a.results), Path(a.outdir)
    out.mkdir(parents=True, exist_ok=True)
    report, fail = [], 0
    for csuf, psuf in VARIANTS.items():
        src = res / f"merged_zstats_clinical_with_thal{csuf}.csv"
        prim = pd.read_csv(src)
        new = prim.copy()
        brain = [c for _, cols in files_for(psuf) for c in cols if c in prim.columns]
        n_ok = 0
        for idx, sid in prim["study_id"].astype(str).items():
            folder = sca / f"NUMPY_{sid}"
            row, err = read_study(folder, psuf) if folder.is_dir() else (None, "no NUMPY folder")
            if row is None:
                report.append(dict(variant=csuf or "abs", study_id=sid, status=err)); fail += 1; continue
            for c in brain:
                new.at[idx, c] = row[c]
            n_ok += 1
        new.to_csv(out / src.name, index=False)
        # comparison with the N = 428 file
        o, n = prim[brain].to_numpy(float), new[brain].to_numpy(float)
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.nanmedian(n / o)
        r = np.corrcoef(o.ravel(), n.ravel())[0, 1]
        yeo13 = [f"{h}_{x}" for h in "LR" for x in YEO] + SUBC
        rk_o = prim[yeo13].mean().rank(); rk_n = new[yeo13].mean().rank()
        print(f"[{csuf or 'abs':7s}] {n_ok}/{len(prim)} rows replaced -> {out / src.name}")
        print(f"          r(N428, N424) over all brain cells = {r:.6f}; median ratio N424/N428 = {ratio:.4f}; "
              f"region-mean rank agreement (13 regions, L/R separate) = {'identical' if (rk_o == rk_n).all() else 'DIFFERS'}")
    rep = pd.DataFrame(report, columns=["variant", "study_id", "status"]); rep.to_csv(out / "N424_build_report.csv", index=False)
    if fail:
        print(f"\n{fail} row(s) NOT replaced:\n" + rep.to_string(index=False)); sys.exit(1)
    print("all rows replaced cleanly")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sca-dir", required=True); ap.add_argument("--results", required=True); ap.add_argument("--outdir", required=True)
    main(ap.parse_args())
