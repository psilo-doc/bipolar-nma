#!/usr/bin/env python3
"""
Workstream C — seed-extent sensitivity (R1 M2: 4-mm vs 8-mm sphere radii).

Treats seed extent as a study-level quantity (log seed volume, number of foci) with no study-type label.
  1. Does seed extent predict a study's overall map level?             (Spearman, all studies)
  2. Is the network RANKING sensitive to seed extent?                   pooled profile in seed-volume tertiles; rank agreement
  3. Pooled network means adjusted for seed extent                      (WLS, log seed volume as covariate; marginal mean at the sample mean)
  4. Optional: uniform-radius comparison. If --alt-input is given (a merged CSV built from CT seeds at 4 mm, or full
     DK parcels), pooled profiles and ranking are compared with the primary 8-mm run.

Outputs (in --outdir): seed_extent_vs_level.csv, pooled_networks_by_seed_tertile.csv, pooled_networks_seed_adjusted.csv,
                        rank_agreement.csv, [alt_radius_comparison.csv], C_settings.json
"""
import argparse, json
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats
from rev_common import load, YEO, SUBCORT, wmean, boot_ci


def profile(dm, cols, n_boot, seed):
    rows = []
    for c in cols:
        x = pd.to_numeric(dm[c], errors="coerce"); m = x.notna() & (dm["w"] > 0)
        if m.sum() < 5: continue
        lo, hi = boot_ci(x[m], dm.loc[m, "w"], n_boot=n_boot, seed=seed)
        rows.append(dict(network=c, n=int(m.sum()), weighted_mean_z=wmean(x[m], dm.loc[m, "w"]), ci_lo=lo, ci_hi=hi))
    out = pd.DataFrame(rows); out["rank"] = out["weighted_mean_z"].rank(ascending=False).astype(int)
    return out


def main(a):
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    df, nets, subc = load(a.input, a.seed_volume)
    cols = nets + subc
    dm = df[df["_main"]].copy()
    dm["level"] = dm[nets].mean(axis=1)
    sv = dm.dropna(subset=["log_seed_vox"])
    print(f"[INFO] main {len(dm)}; with seed volume {len(sv)}")

    # 1. seed extent vs level
    rho, p = stats.spearmanr(sv["log_seed_vox"], sv["level"]); rho2, p2 = stats.spearmanr(sv["n_foci"].fillna(0), sv["level"])
    pd.DataFrame([dict(predictor="log_seed_vox", n=len(sv), spearman_rho=float(rho), p=float(p)),
                  dict(predictor="n_foci", n=len(sv), spearman_rho=float(rho2), p=float(p2))]).to_csv(out / "seed_extent_vs_level.csv", index=False)

    # 2. profile by seed-volume tertile
    # tertile edges taken from the sorted values at positions n//3 and 2n//3 (right-inclusive), so that ties at an
    # edge are binned identically on every pandas/numpy version (rev2, 8 Nov 2026; replaces pd.qcut)
    _srt = np.sort(sv["log_seed_vox"].to_numpy(float)); _n = len(_srt); _e1, _e2 = _srt[_n // 3], _srt[2 * _n // 3]
    sv["tertile"] = pd.Categorical(np.where(sv["log_seed_vox"] <= _e1, "small", np.where(sv["log_seed_vox"] <= _e2, "medium", "large")),
                                   categories=["small", "medium", "large"])
    tert = pd.concat([profile(sv[sv.tertile == t], cols, a.n_boot, a.seed).assign(tertile=t) for t in ["small", "medium", "large"]])
    tert.to_csv(out / "pooled_networks_by_seed_tertile.csv", index=False)
    prim = profile(dm, cols, a.n_boot, a.seed).set_index("network")
    ra = []
    for t in ["small", "medium", "large"]:
        pt = tert[tert.tertile == t].set_index("network")
        common = [c for c in nets if c in pt.index]
        ra.append(dict(comparison=f"primary_vs_{t}_seed_tertile", n_networks=len(common), spearman=float(stats.spearmanr(prim.loc[common, "weighted_mean_z"], pt.loc[common, "weighted_mean_z"])[0]),
                       top2_primary=",".join(prim.loc[nets, "weighted_mean_z"].sort_values(ascending=False).index[:2]), top2_other=",".join(pt.loc[common, "weighted_mean_z"].sort_values(ascending=False).index[:2])))

    # 3. seed-adjusted pooled means
    adj = []
    for c in cols:
        x = pd.to_numeric(sv[c], errors="coerce"); m = x.notna() & (sv["w"] > 0)
        y = x[m].to_numpy(float); w = sv.loc[m, "w"].to_numpy(float)
        C = sv.loc[m, ["log_seed_vox"]].to_numpy(float); C = C - C.mean(0)   # rev2: log seed volume only (no n-foci adjustment)
        r = sm.WLS(y, sm.add_constant(C), weights=w).fit(cov_type="HC3")
        adj.append(dict(network=c, n=int(m.sum()), weighted_mean_z=wmean(y, w), seed_adjusted_mean_z=float(r.params[0]), se=float(r.bse[0]),
                        beta_log_seed_vox=float(r.params[1]), p_log_seed_vox=float(r.pvalues[1])))
    adj = pd.DataFrame(adj); adj["rank_unadjusted"] = adj.weighted_mean_z.rank(ascending=False).astype(int); adj["rank_adjusted"] = adj.seed_adjusted_mean_z.rank(ascending=False).astype(int)
    adj.to_csv(out / "pooled_networks_seed_adjusted.csv", index=False)
    aa = adj.set_index("network").loc[nets]
    ra.append(dict(comparison="unadjusted_vs_seed_adjusted", n_networks=len(nets), spearman=float(stats.spearmanr(aa.weighted_mean_z, aa.seed_adjusted_mean_z)[0]),
                   top2_primary=",".join(aa.weighted_mean_z.sort_values(ascending=False).index[:2]), top2_other=",".join(aa.seed_adjusted_mean_z.sort_values(ascending=False).index[:2])))

    # 4. optional uniform-radius comparison
    if a.alt_input:
        da, _, _ = load(a.alt_input); da = da[da["_main"]]
        alt = profile(da, cols, a.n_boot, a.seed).set_index("network")
        comp = prim[["weighted_mean_z", "rank"]].join(alt[["weighted_mean_z", "rank"]], lsuffix="_8mm_primary", rsuffix="_alt")
        comp.to_csv(out / "alt_radius_comparison.csv")
        ra.append(dict(comparison=f"primary_vs_alt({Path(a.alt_input).name})", n_networks=len(nets), spearman=float(stats.spearmanr(prim.loc[nets, "weighted_mean_z"], alt.loc[nets, "weighted_mean_z"])[0]),
                       top2_primary=",".join(prim.loc[nets, "weighted_mean_z"].sort_values(ascending=False).index[:2]), top2_other=",".join(alt.loc[nets, "weighted_mean_z"].sort_values(ascending=False).index[:2])))
    ra = pd.DataFrame(ra); ra.to_csv(out / "rank_agreement.csv", index=False)
    json.dump(dict(input=str(a.input), alt_input=a.alt_input, seed_volume=a.seed_volume, n_boot=a.n_boot, seed=a.seed), open(out / "C_settings.json", "w"), indent=2)
    print(pd.read_csv(out / "seed_extent_vs_level.csv").round(3).to_string(index=False))
    print(adj[["network", "weighted_mean_z", "seed_adjusted_mean_z", "rank_unadjusted", "rank_adjusted", "p_log_seed_vox"]].round(3).to_string(index=False))
    print(ra.round(3).to_string(index=False)); print(f"[OK] {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True); ap.add_argument("--seed-volume", required=True); ap.add_argument("--outdir", required=True)
    ap.add_argument("--alt-input", default=None, help="merged CSV from an alternative CT seed radius (4 mm / full parcel) for the uniform-radius comparison")
    ap.add_argument("--n-boot", type=int, default=10000); ap.add_argument("--seed", type=int, default=7)
    main(ap.parse_args())
