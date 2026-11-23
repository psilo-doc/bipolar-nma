"""Positive and negative connectivity components against relocated seeds, derived as (|Z| ± signed)/2 per study, as for rev 1 (REVISION_LOG 10 Nov 20:25).
Usage: python3 make_s12_components_v2.py <results_dir> <merged_csv>   -> <results_dir>/analysis_N424_cfg_signed/TableS12_components_pos_neg.csv"""
import sys
import numpy as np, pandas as pd
RES, MERGED = sys.argv[1], sys.argv[2]
REG = ["Visual", "Somatomotor", "DorsalAttention", "VentralAttention", "Limbic", "Control", "Default", "Thalamus", "Caudate", "Putamen", "Pallidum", "Hippocampus", "Amygdala"]
A = pd.read_csv(f"{RES}/analysis_N424_cfg/null_extracted_values.csv"); S = pd.read_csv(f"{RES}/analysis_N424_cfg_signed/null_extracted_values.csv")
M = pd.read_csv(MERGED); main = M[pd.to_numeric(M.main_analysis, errors="coerce") == 1].set_index("study_id")
def split(df):
    obs = df[df.kind == "numpy"].set_index("study_id")[REG]
    nul = df[df["set"].str.match(r"^NULLC\d+_")].groupby("study_id")[REG].mean()
    return obs, nul
oa, na = split(A); osg, nsg = split(S)
ids = [s for s in main.index if s in oa.index and s in osg.index and s in na.index and s in nsg.index]
w = main.loc[ids, "n_patients"].astype(float).values
rng = np.random.default_rng(7); B = 10000; n = len(ids); boot = rng.integers(0, n, size=(B, n))
rows = []
for comp, sign in (("positive", 1), ("negative", -1)):
    O = (oa.loc[ids, REG].values + sign * osg.loc[ids, REG].values) / 2
    N = (na.loc[ids, REG].values + sign * nsg.loc[ids, REG].values) / 2
    D = O - N
    for j, r in enumerate(REG):
        obs = np.average(O[:, j], weights=w); nul = np.average(N[:, j], weights=w); diff = np.average(D[:, j], weights=w)
        bs = np.array([np.average(D[b, j], weights=w[b]) for b in boot]); lo, hi = np.percentile(bs, [2.5, 97.5])
        rows.append(dict(component=comp, region=r, observed=round(obs, 3), null=round(nul, 3), diff=round(diff, 3), ci_lo=round(lo, 3), ci_hi=round(hi, 3)))
out = pd.DataFrame(rows); out.to_csv(f"{RES}/analysis_N424_cfg_signed/TableS12_components_pos_neg.csv", index=False)
print(f"{len(ids)} studies; written", f"{RES}/analysis_N424_cfg_signed/TableS12_components_pos_neg.csv"); print(out.to_string(index=False))
