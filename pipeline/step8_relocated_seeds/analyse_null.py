#!/usr/bin/env python3
"""Matched random-seed null: analysis (run on the Mac after results/ is rsynced from Trillium).

Reads results/<set>/{lh,rh}.Yeo7stats.txt and sub.cortical.txt (mri_segstats --avgwf of the
|Z| map, exactly as step 6 produced them for the real studies) for NUMPY_<study> (real seeds,
numpy implementation = validation) and NULL<r>_<study> (matched random seeds).  Compares with
the published values in merged_zstats_clinical_with_thal.csv for the 121 main-analysis studies,
with the same sample-size weights.
usage: analyse_null.py [results_dir] [merged_csv] [out_dir]
"""
import sys, os, numpy as np, pandas as pd
from scipy import stats
HERE = os.path.dirname(os.path.abspath(__file__))
RES = sys.argv[1] if len(sys.argv) > 1 else f'{HERE}/results'
MERGED = sys.argv[2] if len(sys.argv) > 2 else f'{HERE}/../code_package_2026-11-08/data/merged_zstats_clinical_with_thal.csv'
OUT = sys.argv[3] if len(sys.argv) > 3 else f'{HERE}/results/analysis'
NULLRE = sys.argv[4] if len(sys.argv) > 4 else r'^NULLC\d+_'          # set-name prefix of the relocated seed sets (NULLC<r>_<study>)
SUF = sys.argv[5] if len(sys.argv) > 5 else ''                   # parcellation file suffix: '' (|Z|), '_signed', '_pos', '_neg'; MERGED must be the matching merged CSV
import re
os.makedirs(OUT, exist_ok=True)
NET = ['Visual', 'Somatomotor', 'DorsalAttention', 'VentralAttention', 'Limbic', 'Control', 'Default']
SUB = ['Thalamus', 'Caudate', 'Putamen', 'Pallidum', 'Hippocampus', 'Amygdala']
rng = np.random.default_rng(20261109)

def read_set(d):
    vals = {}
    for f, labs in ((f'lh.Yeo7stats{SUF}.txt', [f'L_{n}' for n in NET]), (f'rh.Yeo7stats{SUF}.txt', [f'R_{n}' for n in NET]),
                    (f'sub.cortical_HO{SUF}.txt', [f'{h}_{s}' for h in 'LR' for s in SUB])):   # corrected Harvard-Oxford read-out (not the old subcort-atlas)
        p = f'{d}/{f}'
        if not os.path.exists(p): return None
        v = [float(x) for x in open(p).read().split()]
        if len(v) != len(labs): return None
        vals.update(zip(labs, v))
    return vals

rows = []
for s in sorted(os.listdir(RES)):
    if not (s.startswith('NUMPY_') or re.match(NULLRE, s)): continue
    v = read_set(f'{RES}/{s}')
    if v is None: print('incomplete:', s); continue
    kind, study = ('numpy', s[6:]) if s.startswith('NUMPY_') else (s.split('_')[0], s.split('_', 1)[1])
    rows.append(dict(set=s, kind=kind, study_id=study, **v))
R = pd.DataFrame(rows)
EXCL = f'{RES}/exclude_sets.txt'   # null realisations invalid because the seed fell outside most participants' brain masks (nmiss large)
if os.path.exists(EXCL):
    bad = [l.split()[0] for l in open(EXCL) if l.strip() and not l.startswith('#')]
    print('excluded sets:', [b for b in bad if b in set(R.set)]); R = R[~R.set.isin(bad)].reset_index(drop=True)
for n in NET + SUB: R[n] = (R[f'L_{n}'] + R[f'R_{n}']) / 2
R.to_csv(f'{OUT}/null_extracted_values.csv', index=False)

m = pd.read_csv(MERGED); m['main'] = pd.to_numeric(m.main_analysis, errors='coerce').fillna(0).astype(int)
obs = m[m.main == 1].set_index('study_id')
for n in NET + SUB: obs[n] = (obs[f'L_{n}'] + obs[f'R_{n}']) / 2
w = obs.n_patients.astype(float)
studies = obs.index.tolist(); print(f'{len(studies)} main-analysis studies; sets read: {R.kind.value_counts().to_dict()}')
def wmean(v, ww): return float(np.average(v, weights=ww))
def boot(v, ww, B=10000):
    idx = rng.integers(0, len(v), (B, len(v))); vv, www = np.asarray(v)[idx], np.asarray(ww)[idx]
    return np.percentile((vv * www).sum(1) / www.sum(1), [2.5, 97.5])

lines = []
# ---------- 1. validation: numpy re-implementation vs published FSL values (same real seeds)
num = R[R.kind == 'numpy'].set_index('study_id').reindex(studies)
if num[NET].notna().all().all():
    REG = NET + SUB
    d = (num[REG] - obs[REG]); r_all = np.corrcoef(num[REG].values.ravel(), obs[REG].values.ravel())[0, 1]
    dsub = (num[SUB] - obs[SUB])
    lines += ['## Validation: numpy pipeline vs published FSL pipeline (121 studies x 13 regions)',
              f'per-value r = {r_all:.4f}; mean abs difference = {d.abs().values.mean():.3f}; max abs difference = {d.abs().values.max():.3f}',
              f'subcortical only (HO atlas): mean abs difference = {dsub.abs().values.mean():.3f}; max = {dsub.abs().values.max():.3f}',
              'pooled weighted mean |Z| (FSL / numpy): ' + '; '.join(f'{n} {wmean(obs[n], w):.2f}/{wmean(num[n], w):.2f}' for n in REG),
              f'ranking agreement (Spearman over 7 networks): {stats.spearmanr([wmean(obs[n], w) for n in NET], [wmean(num[n], w) for n in NET])[0]:.3f}', '']
else:
    lines += ['## Validation: NUMPY_ sets incomplete for the 121 studies — ' + str(num[NET].isna().any(axis=1).sum()) + ' missing', '']

# ---------- 2. null profile per realisation and pooled
reals = sorted(R[R.kind != 'numpy'].kind.unique())
prof = []
for rk in reals:
    nr = R[R.kind == rk].set_index('study_id').reindex(studies)
    miss = nr[NET].isna().any(axis=1).sum()
    if miss: print(f'{rk}: {miss} studies missing')
    ok = nr[NET].notna().all(axis=1)
    prof.append({**{'realisation': rk}, **{n: wmean(nr.loc[ok, n], w[ok]) for n in NET + SUB}})
prof = pd.DataFrame(prof).set_index('realisation'); prof.to_csv(f'{OUT}/null_profile_by_realisation.csv')
nullmean = R[R.kind != 'numpy'].groupby('study_id')[NET + SUB].mean().reindex(studies)   # mean over realisations per study
ok = nullmean[NET].notna().all(axis=1)

tab = []
for n in NET + SUB:
    o = obs.loc[ok, n]; nl = nullmean.loc[ok, n]; ww = w[ok]; on = num.loc[ok, n]
    diff = o - nl; ci = boot(diff, ww); dn = on - nl; cin = boot(dn, ww)
    tab.append(dict(region=n, observed=wmean(o, ww), observed_ci=boot(o, ww), observed_numpy=wmean(on, ww), null=wmean(nl, ww), null_range=(prof[n].min(), prof[n].max()),
                    null_ci=boot(nl, ww), diff=wmean(diff, ww), diff_ci_lo=ci[0], diff_ci_hi=ci[1],
                    diff_numpy=wmean(dn, ww), diff_numpy_ci_lo=cin[0], diff_numpy_ci_hi=cin[1], ratio_numpy=wmean(on, ww) / wmean(nl, ww),
                    obs_conv=int((o >= 3).sum()), null_conv=float((R[R.kind != 'numpy'].set_index('study_id').loc[ok.index[ok], n] >= 3).mean() * ok.sum()),
                    ratio=wmean(o, ww) / wmean(nl, ww)))
T = pd.DataFrame(tab)
T['observed_ci'] = T.observed_ci.apply(lambda c: f'{c[0]:.2f}–{c[1]:.2f}'); T['null_ci'] = T.null_ci.apply(lambda c: f'{c[0]:.2f}–{c[1]:.2f}')
T['null_range'] = T.null_range.apply(lambda c: f'{c[0]:.2f}–{c[1]:.2f}')
T.to_csv(f'{OUT}/TableS12_observed_vs_null.csv', index=False, float_format='%.3f')

cort = T[T.region.isin(NET)].copy()
rho_rank = stats.spearmanr(cort.observed, cort.null)
lines += [f'## Observed vs matched random-seed null ({len(reals)} realisations; {ok.sum()} studies; sample-size weights)',
          cort[['region', 'observed', 'observed_ci', 'null', 'null_range', 'diff', 'diff_ci_lo', 'diff_ci_hi', 'ratio', 'obs_conv', 'null_conv']].round(2).to_string(index=False),
          '', 'Like-for-like (observed recomputed with the same numpy implementation as the null):',
          cort[['region', 'observed_numpy', 'null', 'diff_numpy', 'diff_numpy_ci_lo', 'diff_numpy_ci_hi', 'ratio_numpy']].round(2).to_string(index=False),
          f'Spearman rho between observed and null network profiles (7 networks): {rho_rank[0]:.2f} (P = {rho_rank[1]:.2f})',
          'Observed ranking:   ' + ' > '.join(cort.sort_values('observed', ascending=False).region),
          'Null ranking:       ' + ' > '.join(cort.sort_values('null', ascending=False).region),
          'Observed − null:    ' + ' > '.join(cort.sort_values('diff', ascending=False).region),
          'Observed / null:    ' + ' > '.join(cort.sort_values('ratio', ascending=False).region), '',
          '### Subcortical (like-for-like, numpy observed vs null)', T[T.region.isin(SUB)][['region', 'observed_numpy', 'null', 'null_range', 'diff_numpy', 'diff_numpy_ci_lo', 'diff_numpy_ci_hi', 'ratio_numpy']].round(2).to_string(index=False), '']

# ---------- 3. per-study: does seed extent explain the null?  and study-level exceedance
nl_level = nullmean.loc[ok, NET].mean(1); ob_level = obs.loc[ok, NET].mean(1)
lines += ['## Study level', f'mean |Z| over 7 networks: observed vs study-matched null, Spearman rho = {stats.spearmanr(ob_level, nl_level)[0]:.2f}',
          f'studies whose observed 7-network mean exceeds their own null mean: {(ob_level > nl_level).sum()} of {ok.sum()}',
          f'weighted mean of (observed − null) 7-network level: {wmean(ob_level - nl_level, w[ok]):.2f} (95% CI {boot(ob_level - nl_level, w[ok])[0]:.2f}–{boot(ob_level - nl_level, w[ok])[1]:.2f})', '']
open(f'{OUT}/null_analysis_summary.md', 'w').write('\n'.join(lines)); print('\n'.join(lines)); print('written to', OUT)
