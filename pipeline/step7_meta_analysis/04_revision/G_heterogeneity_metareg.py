#!/usr/bin/env python3
"""
Workstream G — heterogeneity, multivariable meta-regression, hemisphere-specific values,
protocol-planned subgroups (R2 m2, R1 M4, R1 M6, R1 R2).

Heterogeneity: per-study network Z has no reported SE, so a heteroscedastic random-effects model is
fitted by ML:  z_i ~ N(mu, tau2 + c / n_i)  (within-study variance scaled by 1/n_patients, scale c
estimated from the data).  Reports mu, tau2, c, I2 = tau2 / (tau2 + v_typ) with v_typ = c / median(n),
and a 95% prediction interval mu ± t_{k-2} * sqrt(tau2 + SE(mu)^2).

Outputs (in --outdir):
  heterogeneity_by_network.csv
  metareg_univariable.csv       each moderator alone (WLS n-weighted, HC3 p, permutation p), all networks
  metareg_multivariable.csv     all main moderators together, complete cases, HC3 p, VIFs
  hemisphere_specific.csv       pooled mean + CI for each L_/R_ Yeo column, and L-R paired difference
  protocol_subgroups.csv        comorbidity_excluded (1 vs 0); medication-naive (on_medication_perc==0 vs >0); psychosis_recruited
  G_settings.json
"""
import argparse, json
from pathlib import Path
import numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats, optimize
from rev_common import load, YEO, SUBCORT, wmean, boot_ci, freedman_lane_p, fdr

UNI = ["age_patients", "pct_male", "perc_bd_1", "illness_duration_years", "age_onset_years", "lithium_perc", "antipsychotic_perc",
       "antidepressant_perc", "on_medication_perc", "nos_total", "n_patients", "log_seed_vox", "n_foci"]
MULTI = ["age_patients", "pct_male", "perc_bd_1", "illness_duration_years", "lithium_perc", "antipsychotic_perc", "antidepressant_perc", "nos_total", "log_seed_vox"]


def het_model(y, n):
    y = np.asarray(y, float); n = np.asarray(n, float); k = len(y)
    def nll(theta):
        tau2, c = np.exp(theta)
        v = tau2 + c / n
        mu = np.sum(y / v) / np.sum(1 / v)
        return 0.5 * np.sum(np.log(v) + (y - mu) ** 2 / v)
    best = min((optimize.minimize(nll, x0, method="Nelder-Mead") for x0 in [[0, 2], [-2, 4], [1, 0]]), key=lambda r: r.fun)
    tau2, c = np.exp(best.x); v = tau2 + c / n
    mu = np.sum(y / v) / np.sum(1 / v); se_mu = np.sqrt(1 / np.sum(1 / v))
    v_typ = c / np.median(n); I2 = tau2 / (tau2 + v_typ)
    identified = bool(v_typ > 1e-3 * max(tau2, 1e-12))   # within-study component separable from tau2
    if not identified: I2 = np.nan
    t = stats.t.ppf(0.975, max(k - 2, 1)); pi = (mu - t * np.sqrt(tau2 + se_mu ** 2), mu + t * np.sqrt(tau2 + se_mu ** 2))
    # Cochran-style Q using the fitted within-study variances
    vw = c / n; mu_fe = np.sum(y / vw) / np.sum(1 / vw); Q = float(np.sum((y - mu_fe) ** 2 / vw))
    return dict(k=k, mu=mu, se_mu=se_mu, ci_lo=mu - 1.96 * se_mu, ci_hi=mu + 1.96 * se_mu, tau2=tau2, tau=np.sqrt(tau2), c=c,
                I2_approx=I2, I2_identified=identified, pi_lo=pi[0], pi_hi=pi[1], Q=Q, Q_df=k - 1, Q_p=float(1 - stats.chi2.cdf(Q, k - 1)))


def main(a):
    rng = np.random.default_rng(a.seed)
    out = Path(a.outdir); out.mkdir(parents=True, exist_ok=True)
    df, nets, subc = load(a.input, a.seed_volume)
    cols = nets + subc
    dm = df[df["_main"]].copy()
    for c in set(UNI + MULTI):
        if c in dm.columns: dm[c] = pd.to_numeric(dm[c], errors="coerce")
        else: dm[c] = np.nan
    print(f"[INFO] main studies {len(dm)}")

    # ---- heterogeneity
    het = []
    for c in cols:
        x = pd.to_numeric(dm[c], errors="coerce"); m = x.notna() & (dm["w"] > 0)
        het.append(dict(network=c, **het_model(x[m], dm.loc[m, "w"])))
    het = pd.DataFrame(het); het.to_csv(out / "heterogeneity_by_network.csv", index=False)

    # ---- univariable meta-regression with permutation p
    uni = []
    for pred in UNI:
        for c in cols:
            x = pd.to_numeric(dm[c], errors="coerce"); z = dm[pred]
            m = x.notna() & z.notna() & (dm["w"] > 0)
            if m.sum() < 10: continue
            y = x[m].to_numpy(float); zz = z[m].to_numpy(float); ww = dm.loc[m, "w"].to_numpy(float)
            zz_s = (zz - zz.mean()) / (zz.std() if zz.std() > 0 else 1)
            X = np.column_stack([np.ones_like(zz_s), zz_s])
            r = sm.WLS(y, X, weights=ww).fit(cov_type="HC3")
            b, pp = freedman_lane_p(y, X, ww, 1, a.n_perm, rng)
            uni.append(dict(predictor=pred, network=c, n=int(m.sum()), beta_per_sd=float(r.params[1]), p_hc3=float(r.pvalues[1]), p_perm=pp))
    uni = pd.DataFrame(uni)
    uni["q_perm"] = uni.groupby("predictor", group_keys=False)["p_perm"].apply(fdr)
    uni["q_hc3"] = uni.groupby("predictor", group_keys=False)["p_hc3"].apply(fdr)
    uni.to_csv(out / "metareg_univariable.csv", index=False)

    # ---- multivariable (complete cases), VIFs
    preds = [p for p in MULTI if dm[p].notna().sum() >= 20]
    cc = dm.dropna(subset=preds); cc = cc[cc["w"] > 0]
    Z = cc[preds].to_numpy(float); Z = (Z - Z.mean(0)) / np.where(Z.std(0) > 0, Z.std(0), 1)
    vif = {}
    for j in range(Z.shape[1]):
        others = np.delete(Z, j, axis=1); r2 = sm.OLS(Z[:, j], sm.add_constant(others)).fit().rsquared
        vif[preds[j]] = float(1 / (1 - r2)) if r2 < 1 else np.inf
    multi = []
    for c in cols:
        y = pd.to_numeric(cc[c], errors="coerce").to_numpy(float); m = np.isfinite(y)
        X = np.column_stack([np.ones(m.sum()), Z[m]])
        r = sm.WLS(y[m], X, weights=cc.loc[m, "w"].to_numpy(float)).fit(cov_type="HC3")
        for j, p in enumerate(preds):
            multi.append(dict(network=c, predictor=p, n=int(m.sum()), beta_per_sd=float(r.params[1 + j]), p_hc3=float(r.pvalues[1 + j]), vif=vif[p], r2=float(r.rsquared)))
    multi = pd.DataFrame(multi); multi["q_hc3"] = multi.groupby("predictor", group_keys=False)["p_hc3"].apply(fdr)
    multi.to_csv(out / "metareg_multivariable.csv", index=False)

    # ---- hemisphere-specific
    hemi = []
    for n in YEO:
        L, R = pd.to_numeric(dm[f"L_{n}"], errors="coerce"), pd.to_numeric(dm[f"R_{n}"], errors="coerce")
        m = L.notna() & R.notna() & (dm["w"] > 0); w = dm.loc[m, "w"]
        lo_l, hi_l = boot_ci(L[m], w, a.n_boot, seed=a.seed); lo_r, hi_r = boot_ci(R[m], w, a.n_boot, seed=a.seed)
        d = (L[m] - R[m]).to_numpy(float); X = np.ones((len(d), 1)); r = sm.WLS(d, X, weights=w.to_numpy(float)).fit(cov_type="HC3")
        hemi.append(dict(network=n, n=int(m.sum()), L_mean=wmean(L[m], w), L_ci_lo=lo_l, L_ci_hi=hi_l, R_mean=wmean(R[m], w), R_ci_lo=lo_r, R_ci_hi=hi_r,
                         L_minus_R=float(r.params[0]), p_hc3=float(r.pvalues[0])))
    hemi = pd.DataFrame(hemi); hemi["q"] = fdr(hemi["p_hc3"]); hemi.to_csv(out / "hemisphere_specific.csv", index=False)

    # ---- protocol-planned subgroups
    sub = []
    defs = {"ComorbidityExcluded_Yes-vs-No": dm["comorbidity_excluded"].map({0: 0.0, 1: 1.0}) if "comorbidity_excluded" in dm else None,
            "MedicationNaive_Naive-vs-Medicated": np.where(dm["on_medication_perc"].notna(), (dm["on_medication_perc"] == 0).astype(float), np.nan),
            "PsychosisRecruited_Yes-vs-No": pd.to_numeric(dm["psychosis_recruited"], errors="coerce").map({0: 0.0, 1: 1.0})}
    for label, g in defs.items():
        if g is None: continue
        g = pd.Series(np.asarray(g, float), index=dm.index)
        for c in cols:
            x = pd.to_numeric(dm[c], errors="coerce"); m = x.notna() & g.notna() & (dm["w"] > 0)
            if m.sum() < 10 or g[m].nunique() < 2: continue
            y = x[m].to_numpy(float); gg = g[m].to_numpy(float); ww = dm.loc[m, "w"].to_numpy(float)
            X = np.column_stack([np.ones_like(gg), gg]); r = sm.WLS(y, X, weights=ww).fit(cov_type="HC3")
            b, pp = freedman_lane_p(y, X, ww, 1, a.n_perm, rng)
            sub.append(dict(contrast=label, network=c, k_group0=int((gg == 0).sum()), k_group1=int((gg == 1).sum()), beta=float(r.params[1]), p_hc3=float(r.pvalues[1]), p_perm=pp))
    sub = pd.DataFrame(sub); sub["q_perm"] = sub.groupby("contrast", group_keys=False)["p_perm"].apply(fdr); sub.to_csv(out / "protocol_subgroups.csv", index=False)

    json.dump(dict(input=str(a.input), n_perm=a.n_perm, n_boot=a.n_boot, seed=a.seed, univariable=UNI, multivariable=preds, multivariable_n=int(len(cc)), vif=vif,
                   heterogeneity_model="ML heteroscedastic random effects: z_i ~ N(mu, tau2 + c/n_i); I2 = tau2/(tau2 + c/median(n))"), open(out / "G_settings.json", "w"), indent=2)
    print(het[["network", "k", "mu", "tau", "I2_approx", "I2_identified", "pi_lo", "pi_hi"]].round(3).to_string(index=False))
    print(f"multivariable complete cases: {len(cc)}; VIFs: " + ", ".join(f"{k}={v:.2f}" for k, v in vif.items()))
    print(multi[multi.q_hc3 < 0.05][["network", "predictor", "beta_per_sd", "p_hc3", "q_hc3"]].round(4).to_string(index=False) or "no multivariable q<.05")
    print((sub.assign(sig=sub.q_perm < 0.05).groupby("contrast")["sig"].sum().astype(int)).rename("n_networks_q<.05").to_string()); print(f"[OK] {out}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True); ap.add_argument("--seed-volume", default=None); ap.add_argument("--outdir", required=True)
    ap.add_argument("--n-perm", type=int, default=10000); ap.add_argument("--n-boot", type=int, default=10000); ap.add_argument("--seed", type=int, default=7)
    main(ap.parse_args())
