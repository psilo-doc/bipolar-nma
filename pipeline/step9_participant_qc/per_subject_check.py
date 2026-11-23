#!/usr/bin/env python3
"""Per-participant comparison of the numpy Z map with the existing FSL dr_stage2 Z map for one study.
usage: per_subject_check.py STUDY SUBJECT_LIST   (prints r, slope, T, and whether the FSL map exists, per participant)"""
import sys, os, numpy as np
from scipy import stats
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import nifti_io, t2z_exact
study, subj_f = sys.argv[1:3]
B = '/scratch/USERNAME/bipolar_network_meta_analysis'
seed = nifti_io.load(f'{B}/HCP_rsfc/SCA_ROIS/{study}/all_peaks.nii.gz')[0] > 0
for sid in [l.strip() for l in open(subj_f) if l.strip()]:
    f_fsl = f'{B}/HCP_rsfc/{sid}/SCA_{study}/dr_stage2_subject00000_Z.nii.gz'
    f_in = f'{B}/input/HCP_fMRI/{sid}/MNINonLinear/Results/rfMRI_REST1_LR/rfMRI_REST1_LR_hp2000_clean.nii.gz'
    if not os.path.exists(f_fsl): print(f'{sid}: no FSL map'); continue
    X, _ = nifti_io.load(f_in); T = X.shape[3]; X = X.reshape(-1, T); full = X.std(1) > 0; Xv = X[full]; Xv -= Xv.mean(1, keepdims=True)
    sm = seed.reshape(-1)[full]; ts = Xv[sm].sum(0) - sm.sum() / full.sum() * Xv.sum(0); ts -= ts.mean(); ts /= np.linalg.norm(ts)
    r = (Xv / np.linalg.norm(Xv, axis=1, keepdims=True)) @ ts; np.clip(r, -0.99999999, 0.99999999, out=r)
    t = r * np.sqrt((T - 2) / (1 - r * r)); z = t2z_exact.t_to_z(t, T - 2)
    fsl = nifti_io.load(f_fsl)[0].reshape(-1)[full]; ok = fsl != 0
    rr = np.corrcoef(z[ok], fsl[ok])[0, 1]; sl = np.polyfit(fsl[ok], z[ok], 1)[0]
    mt = os.path.getmtime(f_fsl)
    print(f'{sid}: T={T} r={rr:.5f} slope={sl:.4f} mean|Z| numpy {np.abs(z[ok]).mean():.3f} fsl {np.abs(fsl[ok]).mean():.3f}  fsl-map date {__import__("time").strftime("%Y-%m-%d", __import__("time").localtime(mt))}', flush=True)
