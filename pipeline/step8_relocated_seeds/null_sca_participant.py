#!/usr/bin/env python3
"""Seed-based connectivity for many seed sets at once, reproducing what the published
pipeline computed with dual_regression (stage 1: spatial regression of the 4D data on the
binary seed mask within the subject's std>0 mask, design demeaned; stage 2: temporal
regression of every voxel on that time series, Z of the regression) — i.e. the per-subject
dr_stage2_subject00000_Z map — for every seed set in SETS, accumulating per-voxel
sum(Z) and sum(Z^2) over the subjects in SUBJECTS so that the group one-sample t
(randomise -1 tstat1) can be formed afterwards (combine_null.py).

usage: null_sca_participant.py SETS.tsv SUBJECTS.txt REF_MASK.nii.gz INPUT_PATTERN OUT.npz
  SETS.tsv       : lines "<set_name>\t<path/to/all_peaks.nii.gz>"
  INPUT_PATTERN  : e.g. /scratch/.../input/HCP_fMRI/{ID}/MNINonLinear/Results/rfMRI_REST1_LR/rfMRI_REST1_LR_hp2000_clean.nii.gz
"""
import sys, time, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import nifti_io, t2z_exact
from scipy import stats
sets_f, subj_f, ref_f, pattern, out_f = sys.argv[1:6]
sets = [l.rstrip('\n').split('\t') for l in open(sets_f) if l.strip()]
names = [s[0] for s in sets]
subjects = [l.strip() for l in open(subj_f) if l.strip()]
refd, refh = nifti_io.load(ref_f); refm = refd > 0; V = int(refm.sum())
refflat = np.flatnonzero(refm.reshape(-1))                    # reference voxels as indices into the flattened volume
Sfull = np.zeros((len(sets), refm.size), bool)
for k, (nm, p) in enumerate(sets):
    m = nifti_io.load(p)[0] > 0
    assert m.shape == refm.shape, (nm, m.shape)
    Sfull[k] = m.reshape(-1)
nseed_total = np.array([float((nifti_io.load(p)[0] > 0).sum()) for _, p in sets])
print(f'{len(sets)} seed sets, {V} reference voxels, {len(subjects)} subjects', flush=True)
ssum = np.zeros((len(sets), V)); ssq = np.zeros((len(sets), V)); nvox = np.zeros(V, np.int32)
nmiss = np.zeros(len(sets), np.int32)   # per set: participants whose mask contains no seed voxel (FSL: NaN map, dropped at merge)
BLOCK = 400
Z_TABLE = {}
def make_table(dof):
    """Exact t->z on a fine grid for ANY |t| (series conversion in log space, matching FSL's T2z with no cap);
    linear interpolation error < 1e-5 in z."""
    tg = np.concatenate([np.arange(0, 12, 0.0005), np.arange(12, 40, 0.01), np.arange(40, 400, 0.05), np.arange(400, 20000, 5.0)])
    zg = t2z_exact.t_to_z(tg, dof)
    return tg, zg
done = []
for sid in subjects:
    t0 = time.time()
    try:
        X, _ = nifti_io.load(pattern.format(ID=sid), dtype=np.float32)
    except Exception as e:
        print(f'{sid}: SKIP ({e})', flush=True); continue
    assert X.shape[:3] == refm.shape, X.shape
    T = X.shape[3]; X = X.reshape(-1, T)                          # all voxels x T
    sd = X.std(1); fullmask = sd > 0                              # dual_regression mask: Tstd > 0 over the WHOLE volume
    Xv = X[fullmask]; del X; Xv -= Xv.mean(1, keepdims=True)      # temporal demean (stage-2 --demean)
    Vm = int(fullmask.sum())
    Sf = np.zeros((len(sets), Vm), np.float32)                    # seed masks on the subject's full mask
    for k in range(len(sets)): Sf[k] = Sfull[k][fullmask]
    ns = Sf.sum(1)
    # stage 1: design = seed mask demeaned over mask voxels -> ts = sum_seed x - (n_s/Vm) sum_all x
    ts = Sf @ Xv - np.outer(ns / Vm, Xv.sum(0))                  # nsets x T
    ts -= ts.mean(1, keepdims=True); nrm = np.linalg.norm(ts, axis=1, keepdims=True)
    empty = (ns == 0) | (nrm[:, 0] == 0); nmiss += empty            # no seed voxel in this participant's mask -> contributes nothing, not counted for this set
    nrm[empty] = 1.0; ts /= nrm; ts[empty] = 0.0
    keep = fullmask[refflat]                                      # which reference voxels are in the subject mask
    idx_in_full = np.cumsum(fullmask)[refflat[keep]] - 1          # positions of those voxels within Xv
    Xk = Xv[idx_in_full]; Xn = (Xk / np.linalg.norm(Xk, axis=1, keepdims=True)).T   # T x (ref voxels in mask)
    del Xk
    dof = T - 2
    if dof not in Z_TABLE: Z_TABLE[dof] = make_table(dof)
    tg, zg = Z_TABLE[dof]
    valid = keep
    for b0 in range(0, len(sets), BLOCK):                        # blocks of seed sets to bound memory
        r = ts[b0:b0 + BLOCK] @ Xn                                # nsets_block x voxels, float32 (Pearson r)
        np.clip(r, -0.99999999, 0.99999999, out=r)                   # |t| <= ~1.1e4 at dof 1198; table covers it
        t = r * np.sqrt(dof / (1.0 - r * r))
        z = np.sign(t) * np.interp(np.abs(t), tg, zg)             # fsl_glm --out_z equivalent: exact t->z for any |t| (no overflow, no cap)
        z[~np.isfinite(z)] = 0.0
        ssum[b0:b0 + BLOCK][:, valid] += z; ssq[b0:b0 + BLOCK][:, valid] += z * z
        del r, t, z
    nvox[valid] += 1; done.append(sid)

    print(f'{sid}: T={T} Vm={Vm} ref_in_mask={int(keep.sum())} seeds_in_mask={ns.min():.0f}-{ns.max():.0f} {time.time()-t0:.0f}s', flush=True)
    del Xv, Xn
np.savez_compressed(out_f, names=np.array(names), ssum=ssum, ssq=ssq, n=nvox, nmiss=nmiss, subjects=np.array(done),
                    ref_shape=np.array(refm.shape), nseed_total=nseed_total)
print(f'saved {out_f}: {len(done)} subjects', flush=True)
