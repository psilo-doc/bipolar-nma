#!/usr/bin/env python3
"""Subgroups vs their own matched null, and null-adjusted group contrasts (Table S13).
Reads results/analysis/null_extracted_values.csv (from analyse_null.py) and the merged clinical CSV.
usage: analyse_null_subgroups.py [extracted_csv] [merged_csv] [out_dir] [null_regex]
Subgroups follow the manuscript: predominant mood (2 = euthymic vs 1/3 = symptomatic; 1 = depressed alone; 4 = unclear excluded),
age bins by sample mean age (0-20, 21-40, >40), BD subtype (1 = BD-I, 2 = BD-II, 3 = mixed/combined).
Null-adjusted contrast: sample-size-weighted least squares of (observed - study null mean) on the group indicator, per region,
P by 10,000 permutations of group labels (|beta|), FDR (BH) over the 13 regions, plus a global test on the mean across regions."""
import sys, os, re, numpy as np, pandas as pd
HERE = os.path.dirname(os.path.abspath(__file__))
EXT = sys.argv[1] if len(sys.argv) > 1 else f'{HERE}/results/analysis/null_extracted_values.csv'
MERGED = sys.argv[2] if len(sys.argv) > 2 else f'{HERE}/../code_package_2026-11-08/data/merged_zstats_clinical_with_thal.csv'
OUT = sys.argv[3] if len(sys.argv) > 3 else f'{HERE}/results/analysis'
NULLRE = sys.argv[4] if len(sys.argv) > 4 else r'^NULLC\d+_'          # set-name prefix of the relocated seed sets (NULLC<r>_<study>)
NET = ['Visual', 'Somatomotor', 'DorsalAttention', 'VentralAttention', 'Limbic', 'Control', 'Default']
SUB = ['Thalamus', 'Caudate', 'Putamen', 'Pallidum', 'Hippocampus', 'Amygdala']; REG = NET + SUB
os.makedirs(OUT, exist_ok=True)
rng = np.random.default_rng(20261110)
R = pd.read_csv(EXT); nul = R[R.set.str.match(NULLRE)].groupby('study_id')[REG].mean()
num = R[R.kind == 'numpy'].set_index('study_id')[REG]
M0 = pd.read_csv(MERGED)
# Row sets follow D_table3_permutation.py: main_analysis == 1 for mood/age/all; subtype_analysis == 1 for the BD-subtype family
# (the subtype rows replace pooled rows by their BD-I/BD-II split rows). Age bins follow rev_common.py: 0-20 = age <= 20; 21-40 = 20 < age < 40; >=40 = age >= 40.
def rowset(col):
    mm = M0[pd.to_numeric(M0[col], errors='coerce').fillna(0) == 1].set_index('study_id')
    st_ = [s for s in mm.index if s in nul.index and s in num.index]
    missing = [s for s in mm.index if s not in st_]
    if missing: print(f'{col}: {len(missing)} rows without null/numpy values:', missing)
    return mm.loc[st_]
m = rowset('main_analysis'); ms = rowset('subtype_analysis')
st = list(m.index); obs = num.loc[st]; nulm = nul.loc[st]; w = m.n_patients.astype(float); adj = obs - nulm
sts = list(ms.index); obs_s = num.loc[sts]; nuls = nul.loc[sts]; w_s = ms.n_patients.astype(float); adj_s = obs_s - nuls
mood = pd.to_numeric(m.predominate_mood, errors='coerce'); age = pd.to_numeric(m.age_patients, errors='coerce'); sub = pd.to_numeric(ms.dominate_bd_type_1_2_combined, errors='coerce')
groups = {'All (main analysis)': pd.Series(True, index=m.index),
          'Predominantly euthymic': mood == 2, 'Symptomatic (depressed or manic)': mood.isin([1, 3]), 'Predominantly depressed': mood == 1, 'Mood unclear': mood == 4,
          'Age 0-20': age <= 20, 'Age 21-40': (age > 20) & (age < 40), 'Age >=40': age >= 40}
groups_sub = {'BD-I': sub == 1, 'BD-II': sub == 2, 'Mixed subtype': sub == 3}
def wmean(v, ww): return float(np.average(v, weights=ww))
def boot(v, ww, B=10000):
    v, ww = np.asarray(v, float), np.asarray(ww, float); idx = rng.integers(0, len(v), (B, len(v)))
    return np.percentile((v[idx] * ww[idx]).sum(1) / ww[idx].sum(1), [2.5, 97.5])
rows = []
for gset, A, O, Nn, W in ((groups, adj, obs, nulm, w), (groups_sub, adj_s, obs_s, nuls, w_s)):
  for g, sel in gset.items():
    sel = sel.fillna(False); k = int(sel.sum())
    if k < 3: continue
    for r in REG:
        d = A.loc[sel, r]; ci = boot(d, W[sel])
        rows.append(dict(group=g, k=k, region=r, observed=wmean(O.loc[sel, r], W[sel]), null=wmean(Nn.loc[sel, r], W[sel]), excess=wmean(d, W[sel]), ci_lo=ci[0], ci_hi=ci[1]))
S13a = pd.DataFrame(rows); S13a.to_csv(f'{OUT}/TableS13a_subgroups_vs_own_null.csv', index=False, float_format='%.3f')

def wls_beta(y, x, ww):
    X = np.c_[np.ones(len(x)), x]; W = np.sqrt(ww)[:, None]; b = np.linalg.lstsq(X * W, y * W[:, 0], rcond=None)[0]; return b[1]
def contrast(sel_a, sel_b, name, nperm=10000, A=None, W=None):
    A = adj if A is None else A; W = w if W is None else W
    sel = (sel_a | sel_b).fillna(False); x = sel_a[sel].astype(float).values; ww = W[sel].values; out = []
    Y = A.loc[sel, REG].values; Yg = Y.mean(1)
    for j, r in enumerate(REG + ['Global (mean of 13 regions)']):
        y = Yg if r.startswith('Global') else Y[:, j]
        b = wls_beta(y, x, ww); perm = np.array([abs(wls_beta(y, rng.permutation(x), ww)) for _ in range(nperm)])
        out.append(dict(contrast=name, k_a=int(sel_a.sum()), k_b=int(sel_b.sum()), region=r, beta_null_adjusted=b, P=(1 + (perm >= abs(b)).sum()) / (nperm + 1)))
    df = pd.DataFrame(out); p = df.loc[~df.region.str.startswith('Global'), 'P'].values
    ranked = np.argsort(p); q = np.empty_like(p); q[ranked] = np.minimum.accumulate((p[ranked] * len(p) / np.arange(1, len(p) + 1))[::-1])[::-1]
    df['q'] = np.nan; df.loc[~df.region.str.startswith('Global'), 'q'] = np.minimum(q, 1); return df
C = pd.concat([contrast(mood == 2, mood.isin([1, 3]), 'Euthymic vs symptomatic'),
               contrast((age > 20) & (age < 40), age <= 20, 'Age 21-40 vs 0-20'),
               contrast(age >= 40, age <= 20, 'Age >=40 vs 0-20'),
               contrast(sub == 2, sub == 1, 'BD-II vs BD-I', A=adj_s, W=w_s)])
C.to_csv(f'{OUT}/TableS13b_null_adjusted_contrasts.csv', index=False, float_format='%.4f')
with open(f'{OUT}/null_subgroup_summary.md', 'w') as f:
    f.write('## Subgroups vs own matched null (excess = observed − null, sample-size weighted; 95% bootstrap CI)\n')
    for g in S13a.group.unique():
        t = S13a[S13a.group == g]; f.write(f'\n### {g} (k = {t.k.iloc[0]})\n' + t[['region', 'observed', 'null', 'excess', 'ci_lo', 'ci_hi']].round(2).to_string(index=False) + '\n')
    f.write('\n## Null-adjusted contrasts (WLS beta on observed − null; permutation P; BH q over 13 regions)\n' + C.round(3).to_string(index=False) + '\n')
print(open(f'{OUT}/null_subgroup_summary.md').read()[:6000]); print('written to', OUT)
