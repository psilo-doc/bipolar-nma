#!/usr/bin/env python3
"""Per-subject comparison of candidate stage-1/stage-2 formulations with the existing FSL dr_stage2 Z maps."""
import sys, os, numpy as np
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import nifti_io
NC = '/scratch/USERNAME/bipolar_network_meta_analysis/null_check'; B = '/scratch/USERNAME/bipolar_network_meta_analysis'
sets = [l.rstrip('\n').split('\t') for l in open(f'{NC}/sets_test.tsv') if l.strip()]
subs = [l.strip() for l in open(f'{NC}/test2.txt') if l.strip()]
refm = nifti_io.load(f'{NC}/MNI152_T1_2mm_brain_mask.nii.gz')[0] > 0
def z_of(ts, Xn, T, dof):
    ts = ts - ts.mean(); ts /= np.linalg.norm(ts)
    r = (Xn @ ts).astype(np.float64); np.clip(r, -0.999999, 0.999999, out=r)
    t = r * np.sqrt(dof / (1 - r**2)); return np.sign(t) * stats.norm.isf(stats.t.sf(np.abs(t), dof))
for sid in subs:
    X, _ = nifti_io.load(f'{B}/input/HCP_fMRI/{sid}/MNINonLinear/Results/rfMRI_REST1_LR/rfMRI_REST1_LR_hp2000_clean.nii.gz')
    T = X.shape[3]; Xr = X[refm]; del X
    sd = Xr.std(1); valid = sd > 0; Xv = Xr[valid]; Xv = Xv - Xv.mean(1, keepdims=True); Vm = valid.sum()
    Xn = Xv / np.linalg.norm(Xv, axis=1, keepdims=True); gsum = Xv.sum(0)
    for nm, p in sets:
        st = nm.replace('NUMPY_', '')
        fsl = nifti_io.load(f'{B}/HCP_rsfc/{sid}/SCA_{st}/dr_stage2_subject00000_Z.nii.gz')[0][refm][valid]
        ok = np.isfinite(fsl) & (fsl != 0)
        m = nifti_io.load(p)[0][refm][valid] > 0; ns = m.sum()
        seed_sum = Xv[m].sum(0)
        variants = {'A demeaned design (seed - global), dof T-2': (seed_sum - ns / Vm * gsum, T - 2),
                    'B raw seed mean, dof T-2': (seed_sum.copy(), T - 2),
                    'A dof T-1': (seed_sum - ns / Vm * gsum, T - 1)}
        for vn, (ts, dof) in variants.items():
            z = z_of(ts, Xn, T, dof)
            r = np.corrcoef(z[ok], fsl[ok])[0, 1]; slope = np.polyfit(fsl[ok], z[ok], 1)[0]
            print(f'{sid} {st:22s} {vn:45s} r={r:.5f} slope={slope:.4f} maxabsdiff={np.abs(z[ok]-fsl[ok]).max():.3f}', flush=True)
        print(f'{sid} {st:22s} FSL Z: mean|Z| {np.abs(fsl[ok]).mean():.3f}, max {np.abs(fsl[ok]).max():.2f}; voxels nonzero {ok.sum()} of {Vm}')
