#!/usr/bin/env python3
"""
Workstream B — network-level inference by between-network contrasts (replaces pooled |Z| >= 3).

Follows the coordinate-based network mapping precedent (Am J Psychiatry 2021;178:1119–1128): unthresholded mean Z per study x Yeo network, modelled with
study as a random effect and network as a within-study factor; post-hoc network-vs-network
contrasts (Šidák and FDR). Sensitivity: n_patients-weighted WLS with study-clustered SE.
Also: pooled weighted means with 10,000-resample bootstrap CIs (precision only), and the
per-study 'convergent studies' count at |Z| >= 3 kept as a descriptive.

Outputs (in --outdir):
  pooled_networks_rev1.csv            weighted mean, 10k bootstrap CI, n, convergent-study count/percent
  network_omnibus.csv                 Wald test for the network factor (mixed model and clustered WLS)
  network_contrasts_mixed.csv         all pairwise contrasts, mixed model (unweighted)
  network_contrasts_clustered.csv     all pairwise contrasts, WLS n-weighted with cluster(study) SE
  B_settings.json
Usage:
  python3 B_between_network.py --input <merged csv> --outdir <dir> [--networks yeo|all]
"""
import argparse, json, itertools
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.formula.api as smf
import statsmodels.api as sm
from scipy import stats
from rev_common import load, YEO, SUBCORT, long_format, wmean, boot_ci, fdr


def pairwise_from_fit(res, levels, label):
    """Pairwise differences between network levels from a fitted model with C(network, Treatment(ref)) coding."""
    params, cov = res.params, res.cov_params()
    names = {lv: (None if lv == levels[0] else f"C(network, Treatment('{levels[0]}'))[T.{lv}]") for lv in levels}
    rows = []
    for a, b in itertools.combinations(levels, 2):
        va = np.zeros(len(params)); vb = np.zeros(len(params))
        if names[a]: va[list(params.index).index(names[a])] = 1
        if names[b]: vb[list(params.index).index(names[b])] = 1
        c = va - vb
        est = float(c @ params.values); se = float(np.sqrt(c @ cov.values @ c))
        z = est / se if se > 0 else np.nan
        p = 2 * (1 - stats.norm.cdf(abs(z))) if np.isfinite(z) else np.nan
        rows.append(dict(model=label, network_a=a, network_b=b, diff_a_minus_b=est, se=se, z=z, p=p))
    out = pd.DataFrame(rows)
    m = len(out)
    out["p_sidak"] = 1 - (1 - out["p"]) ** m
    out["q_fdr"] = fdr(out["p"])
    return out


def main(a):
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    df, nets, subc = load(a.input)
    cols = nets if a.networks == "yeo" else nets + subc
    dm = df[df["_main"]].copy()
    print(f"[INFO] main studies {len(dm)}; networks {cols}")

    # ---- pooled means, 10k bootstrap CI, convergent-study count (descriptive)
    rows = []
    for c in cols:
        x = pd.to_numeric(dm[c], errors="coerce"); m = x.notna() & (dm["w"] > 0)
        lo, hi = boot_ci(x[m], dm.loc[m, "w"], n_boot=a.n_boot, seed=a.seed)
        rows.append(dict(network=c, n=int(m.sum()), weighted_mean_z=wmean(x[m], dm.loc[m, "w"]), ci_lo_boot10k=lo, ci_hi_boot10k=hi,
                         unweighted_mean_z=float(x[m].mean()), n_convergent_abs_z_ge3=int((x[m].abs() >= 3).sum()),
                         pct_convergent=float(100 * (x[m].abs() >= 3).mean())))
    pooled = pd.DataFrame(rows).sort_values("weighted_mean_z", ascending=False)
    pooled["rank"] = np.arange(1, len(pooled) + 1)
    pooled.to_csv(out / "pooled_networks_rev1.csv", index=False)

    # ---- long format, reference = lowest-mean network (so all contrasts vs it are positive)
    lf = long_format(dm, cols)
    ref = pooled["network"].iloc[-1]
    levels = [ref] + [c for c in pooled["network"] if c != ref]
    lf["network"] = pd.Categorical(lf["network"], categories=levels)
    f = f"z ~ C(network, Treatment('{ref}'))"

    # mixed model: study random intercept (mixed-ANOVA analogue of the 2021 precedent)
    mixed = smf.mixedlm(f, lf, groups=lf["study_id"]).fit(reml=True)
    omni = []
    K = len(cols) - 1
    # Wald test on the network fixed effects
    fe = mixed.fe_params; cov_fe = mixed.cov_params().iloc[:len(fe), :len(fe)]
    Lf = np.zeros((K, len(fe)))
    for i in range(K): Lf[i, 1 + i] = 1
    chi = float(Lf @ fe.values @ np.linalg.pinv(Lf @ cov_fe.values @ Lf.T) @ (Lf @ fe.values))
    omni.append(dict(model="mixed_random_intercept_study", test="Wald chi2 (network)", df=K, stat=chi, p=float(1 - stats.chi2.cdf(chi, K)),
                     random_intercept_var=float(mixed.cov_re.iloc[0, 0]), resid_var=float(mixed.scale)))
    con_mixed = pairwise_from_fit(mixed, levels, "mixed_random_intercept_study")

    # clustered WLS (n_patients weights), SE clustered by study
    wls = smf.wls(f, lf, weights=lf["w"]).fit(cov_type="cluster", cov_kwds={"groups": lf["study_id"].astype("category").cat.codes})
    chi2 = float(wls.wald_test(Lf, scalar=True).statistic)
    omni.append(dict(model="wls_nweighted_cluster_study", test="Wald chi2 (network)", df=K, stat=chi2, p=float(1 - stats.chi2.cdf(chi2, K))))
    con_wls = pairwise_from_fit(wls, levels, "wls_nweighted_cluster_study")


    pd.DataFrame(omni).to_csv(out / "network_omnibus.csv", index=False)
    con_mixed.to_csv(out / "network_contrasts_mixed.csv", index=False)
    con_wls.to_csv(out / "network_contrasts_clustered.csv", index=False)
    json.dump(dict(input=str(a.input), networks=cols, reference=ref, n_boot=a.n_boot, seed=a.seed, n_studies=int(len(dm)),
                   note="mixed: unweighted random-intercept (study); clustered: WLS n_patients weights, cluster-robust by study; Šidák over all pairs and FDR"),
              open(out / "B_settings.json", "w"), indent=2)
    print(pooled[["rank", "network", "weighted_mean_z", "ci_lo_boot10k", "ci_hi_boot10k", "pct_convergent"]].round(3).to_string(index=False))
    print(pd.DataFrame(omni)[["model", "test", "stat", "p"]].round(4).to_string(index=False))
    top = con_mixed[(con_mixed.network_a.isin(pooled.network.head(2))) | (con_mixed.network_b.isin(pooled.network.head(2)))]
    print(top[["network_a", "network_b", "diff_a_minus_b", "p", "p_sidak", "q_fdr"]].round(4).to_string(index=False))
    print(f"[OK] {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True); ap.add_argument("--outdir", required=True)
    ap.add_argument("--networks", default="yeo", choices=["yeo", "all"])
    ap.add_argument("--n-boot", type=int, default=10000); ap.add_argument("--seed", type=int, default=7)
    main(ap.parse_args())
