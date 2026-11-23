#!/usr/bin/env python3
"""Control check (controls + any other run set with a v1-identical seed): for every run set whose seed is byte-identical to v1, the parcellation read-outs must equal the v1 N = 424 read-outs.
usage: check_unchanged_identity.py V2_ROI V1_READOUT_ROI V1_PREFIX UNCHANGED_LIST_OUT [ONLY_LIST|-] [V1_SEED_DIR]   (v1 read-outs in <V1_READOUT_ROI>/<V1_PREFIX><set>/, v1 seeds in <V1_SEED_DIR>/<set>/)
"""
import sys, os, numpy as np
v2, v1, pre, out = sys.argv[1:5]; only = set(l.strip() for l in open(sys.argv[5])) if len(sys.argv) > 5 and sys.argv[5] != '-' else None; seeddir = sys.argv[6] if len(sys.argv) > 6 else v1; files = ['lh.Yeo7stats.txt', 'rh.Yeo7stats.txt', 'lh.zstats.txt', 'rh.zstats.txt', 'sub.cortical_HO.txt']
def load(p): return np.loadtxt(p).ravel()
def mask(p):
    import gzip, struct
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import nifti_io; return nifti_io.load(p)[0] > 0
unch, chg, missing, bad = [], [], [], []
for s in sorted(os.listdir(v2)):
    a = f'{v2}/{s}/all_peaks.nii.gz'
    if not os.path.exists(a) or (only is not None and s not in only): continue
    seed_v1 = f'{seeddir}/{s}/all_peaks.nii.gz'; ro_v1 = f'{v1}/{pre}{s}'          # v1 seed sits in <set>/, the v1 N = 424 read-outs in NUMPY_<set>/
    if not (os.path.exists(seed_v1) and os.path.isdir(ro_v1)): missing.append(s); continue
    if not np.array_equal(mask(a), mask(seed_v1)): chg.append(s); continue
    unch.append(s); mx = 0.0
    for f in files:
        p2, p1 = f'{v2}/{s}/{f}', f'{ro_v1}/{f}'
        if not (os.path.exists(p2) and os.path.exists(p1)): bad.append((s, f, 'missing read-out')); continue
        d = np.abs(load(p2) - load(p1)).max(); mx = max(mx, d)
        if d > 1e-6: bad.append((s, f, float(d)))
    print(f'{s:36s} max |v2 - v1| = {mx:.2e}')
open(out, 'w').write('\n'.join(unch) + '\n')
print(f'\nunchanged seeds: {len(unch)}; changed seeds: {len(chg)}; no v1 counterpart: {missing}')
print('changed:', chg); print('FAILURES (should be empty):', bad)
