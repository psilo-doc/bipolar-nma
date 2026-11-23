#!/usr/bin/env python3
"""Combine partial sums into group one-sample t maps (= randomise -1 tstat1) and write
SCA_ROIS/<set>/<set>_randomise_tstat1.nii.gz so the existing step-6 parcellation
scripts run unchanged on these sets.
usage: combine_null.py REF_MASK.nii.gz SCA_ROIS_DIR STUDYLIST_OUT partial1.npz [partial2.npz ...] [--exclude EXCL.npz] [--only LIST.txt]
  --exclude: a partial (same script) holding the contributions of participants to REMOVE (their ssum/ssq/nmiss are subtracted and N reduced)
  --only:    write maps only for the set names in LIST.txt (names must be present in the partials)
"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import nifti_io
args = sys.argv[1:]; excl_f = only_f = None
if '--exclude' in args: i = args.index('--exclude'); excl_f = args[i + 1]; del args[i:i + 2]
if '--only' in args: i = args.index('--only'); only_f = args[i + 1]; del args[i:i + 2]
ref_f, roi_dir, list_out, *parts = args
refd, refh = nifti_io.load(ref_f); refm = refd > 0
ssum = ssq = None; n = None; names = None; subs = []; nmiss = None
for p in parts:
    d = np.load(p, allow_pickle=False)
    nm = d['nmiss'].astype(np.int64) if 'nmiss' in d.files else np.zeros(len(d['names']), np.int64)
    if ssum is None:
        ssum, ssq, n, names, nmiss = d['ssum'].copy(), d['ssq'].copy(), d['n'].astype(np.int64), list(d['names']), nm
    else:
        assert list(d['names']) == names; ssum += d['ssum']; ssq += d['ssq']; n += d['n']; nmiss += nm
    subs += list(d['subjects'])
assert len(set(subs)) == len(subs), 'duplicate subjects across partials'
N = len(subs); print(f'{N} subjects, {len(names)} sets')
if excl_f:
    e = np.load(excl_f, allow_pickle=False); emap = {str(nm): k for k, nm in enumerate(e['names'])}
    idx = np.array([emap[nm] for nm in names]); assert all(nm in emap for nm in names), 'exclude file lacks some sets'
    ssum -= e['ssum'][idx]; ssq -= e['ssq'][idx]; enm = e['nmiss'][idx].astype(np.int64) if 'nmiss' in e.files else 0
    nmiss = nmiss - enm; ne = len(e['subjects']); N -= ne
    print(f'excluded {ne} participants ({", ".join(map(str, e["subjects"]))}) -> N = {N}')
if only_f:
    keep = [l.strip() for l in open(only_f) if l.strip()]; sel = [k for k, nm in enumerate(names) if nm in keep]
    ssum = ssum[sel]; ssq = ssq[sel]; nmiss = nmiss[sel]; names = [names[k] for k in sel]; print(f'writing {len(names)} sets only')
# randomise convention: every participant contributes at every voxel; a participant whose mask excludes the voxel
# contributes Z = 0 (dual_regression writes zeros outside the mask). Sums already equal sums over valid participants,
# so using N (not n_valid) in mean and variance reproduces randomise's one-sample t exactly.
Ns = (N - nmiss).astype(float)[:, None]                        # per-set N: participants with no seed voxel in their mask are dropped for that set (as the FSL merge did)
mean = ssum / Ns; var = (ssq - Ns * mean**2) / (Ns - 1); var[var < 0] = 0
t = mean / np.sqrt(var / Ns); t[(n == 0)[None, :] | ~np.isfinite(t)] = 0
if nmiss.any(): print('sets with dropped participants:', {names[k]: int(nmiss[k]) for k in np.flatnonzero(nmiss)})
with open(list_out, 'w') as f:
    for k, nm in enumerate(names):
        vol = np.zeros(refm.shape, np.float32); vol[refm] = t[k]
        os.makedirs(f'{roi_dir}/{nm}', exist_ok=True)
        nifti_io.save(f'{roi_dir}/{nm}/{nm}_randomise_tstat1.nii.gz', vol, refh)
        f.write(nm + '\n')
print(f'wrote {len(names)} tstat1 maps; N={N} (ttoz df should be {N-1}); list: {list_out}')
