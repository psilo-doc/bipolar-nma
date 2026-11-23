#!/usr/bin/env python3
"""Probe FSL's t->z behaviour on the artefact-dominated participants: compute r and t exactly as before, convert
t->z in log space (no overflow), and compare with FSL's stored Z voxel-by-voxel, binned by |t|.
usage: t2z_fsl_probe.py STUDY SUBJECT [SUBJECT ...]"""
import sys, os, numpy as np
from scipy import stats, special
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import nifti_io
B = '/scratch/USERNAME/bipolar_network_meta_analysis'; study = sys.argv[1]
def z_from_t(t, dof):
    """two-sided-equivalent one-sided z with sign, via log survival; exact where exp() is representable,
    asymptotic inverse-normal beyond (|z| > ~37)."""
    lsf = stats.t.logsf(np.abs(t), dof)                      # log P(T > |t|)
    z = np.empty_like(lsf)
    ok = lsf > -700
    z[ok] = -special.ndtri(np.exp(lsf[ok]))                 # exact
    lp = -lsf[~ok]                                          # -log p, large
    zz = np.sqrt(2 * lp - np.log(2 * lp) - np.log(2 * np.pi))  # asymptotic start
    for _ in range(3):                                      # Newton on log sf of normal
        f = stats.norm.logsf(zz) + lp; zz = zz - f / (-np.exp(stats.norm.logpdf(zz) - stats.norm.logsf(zz)))
    z[~ok] = zz
    return np.sign(t) * z
seed = nifti_io.load(f'{B}/HCP_rsfc/SCA_ROIS/{study}/all_peaks.nii.gz')[0] > 0
for sid in sys.argv[2:]:
    X, _ = nifti_io.load(f'{B}/input/HCP_fMRI/{sid}/MNINonLinear/Results/rfMRI_REST1_LR/rfMRI_REST1_LR_hp2000_clean.nii.gz'); T = X.shape[3]; X = X.reshape(-1, T)
    full = X.std(1) > 0; Xv = X[full]; Xv -= Xv.mean(1, keepdims=True)
    sm = seed.reshape(-1)[full]; ts = Xv[sm].sum(0) - sm.sum() / full.sum() * Xv.sum(0); ts -= ts.mean(); ts /= np.linalg.norm(ts)
    r = (Xv / np.linalg.norm(Xv, axis=1, keepdims=True)) @ ts; r = np.clip(r, -1 + 1e-12, 1 - 1e-12)
    t = r * np.sqrt((T - 2) / (1 - r * r)); z = z_from_t(t, T - 2)
    fsl = nifti_io.load(f'{B}/HCP_rsfc/{sid}/SCA_{study}/dr_stage2_subject00000_Z.nii.gz')[0].reshape(-1)[full]
    print(f'\n{sid}: T={T}  FSL |Z| max {np.abs(fsl).max():.3f}; voxels at FSL max: {(np.abs(np.abs(fsl)-np.abs(fsl).max())<1e-3).sum()};  r range {r.min():.6f}..{r.max():.6f}; |t| max {np.abs(t).max():.1f}')
    for lo, hi in [(0, 5), (5, 10), (10, 20), (20, 40), (40, 80), (80, 200), (200, 1e9)]:
        sel = (np.abs(t) >= lo) & (np.abs(t) < hi)
        if sel.sum() == 0: continue
        print(f'   |t| in [{lo},{hi}): n={sel.sum():7d}  mean z_mine {np.abs(z[sel]).mean():7.3f}  mean z_fsl {np.abs(fsl[sel]).mean():7.3f}  max|diff| {np.abs(z[sel]-fsl[sel]).max():.3f}  sign agreement {np.mean(np.sign(z[sel])==np.sign(fsl[sel])):.3f}')
    okf = np.abs(fsl) < 30; print(f'   voxels with FSL |Z|<30: r(mine,fsl)={np.corrcoef(z[okf],fsl[okf])[0,1]:.6f} slope={np.polyfit(fsl[okf],z[okf],1)[0]:.5f}')
