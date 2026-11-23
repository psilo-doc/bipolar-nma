#!/usr/bin/env python3
"""
Workstream E — direction of effects (R3 #4, R1 M5).

Compares the network profile from all foci (combined, |t|) with decrease-only (neg), increase-only (pos)
and signed seeds, using the four merged CSVs produced by step 2. Reports pooled weighted means with
bootstrap CIs, ranks, and rank agreement with the primary (combined) profile. Also counts studies
contributing to each directional map.

Outputs (in --outdir): pooled_networks_by_direction.csv, direction_rank_agreement.csv, studies_by_direction.csv, E_settings.json
Usage:
  python3 E_direction.py --combined <merged csv> --pos <..._pos.csv> --neg <..._neg.csv> --signed <..._signed.csv> --outdir <dir>
"""
import argparse, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from rev_common import load, YEO, SUBCORT, wmean, boot_ci


def main(a):
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    rows, studies, profiles = [], [], {}
    for name, path in [("combined", a.combined), ("decrease_only", a.neg), ("increase_only", a.pos), ("signed", a.signed)]:
        df, nets, subc = load(path)
        dm = df[df["_main"]].copy()
        cols = nets + subc
        # a study contributes to a directional map if it has any non-missing, non-zero network value
        contrib = dm[nets].abs().sum(axis=1) > 0
        studies.append(dict(direction=name, n_studies_main=int(len(dm)), n_contributing=int(contrib.sum())))
        prof = {}
        for c in cols:
            x = pd.to_numeric(dm[c], errors="coerce"); m = x.notna() & (dm["w"] > 0) & contrib
            if m.sum() < 5: continue
            lo, hi = boot_ci(x[m], dm.loc[m, "w"], n_boot=a.n_boot, seed=a.seed)
            mu = wmean(x[m], dm.loc[m, "w"]); prof[c] = mu
            rows.append(dict(direction=name, network=c, n=int(m.sum()), weighted_mean_z=mu, ci_lo=lo, ci_hi=hi,
                             pct_convergent_abs_z_ge3=float(100 * (x[m].abs() >= 3).mean())))
        profiles[name] = pd.Series(prof)
    res = pd.DataFrame(rows)
    res["rank_within_direction"] = res.groupby("direction")["weighted_mean_z"].rank(ascending=False).astype(int)
    res.to_csv(out / "pooled_networks_by_direction.csv", index=False)
    ra = []
    for name in ["decrease_only", "increase_only", "signed"]:
        common = [c for c in YEO if c in profiles[name].index and c in profiles["combined"].index]
        rho, p = stats.spearmanr(profiles["combined"][common], profiles[name][common])
        ra.append(dict(comparison=f"combined_vs_{name}", n_networks=len(common), spearman_rho=float(rho), p=float(p),
                       top2_combined=",".join(profiles["combined"][common].sort_values(ascending=False).index[:2]),
                       top2_other=",".join(profiles[name][common].sort_values(ascending=False).index[:2])))
    pd.DataFrame(ra).to_csv(out / "direction_rank_agreement.csv", index=False)
    pd.DataFrame(studies).to_csv(out / "studies_by_direction.csv", index=False)
    json.dump(dict(combined=a.combined, pos=a.pos, neg=a.neg, signed=a.signed, n_boot=a.n_boot, seed=a.seed), open(out / "E_settings.json", "w"), indent=2)
    print(res[res.network.isin(YEO)].pivot(index="network", columns="direction", values="weighted_mean_z").round(2).to_string())
    print(pd.DataFrame(ra).round(3).to_string(index=False)); print(pd.DataFrame(studies).to_string(index=False)); print(f"[OK] {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    for k in ["combined", "pos", "neg", "signed"]: ap.add_argument(f"--{k}", required=True)
    ap.add_argument("--outdir", required=True); ap.add_argument("--n-boot", type=int, default=10000); ap.add_argument("--seed", type=int, default=7)
    main(ap.parse_args())
