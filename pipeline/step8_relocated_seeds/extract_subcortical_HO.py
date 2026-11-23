#!/usr/bin/env python3
"""Subcortical read-out with the CORRECTED atlas (Harvard-Oxford subcortical maxprob thr25, 2 mm), as in
fix_subcortical_columns_HO.py: mean of zstats.nii.gz within each label, written as sub.cortical_HO.txt
(12 values: L Thal, Caud, Put, Pall, Hipp, Amyg; then R) for every set directory listed.
usage: extract_subcortical_HO.py HO_atlas.nii.gz SCA_ROIS_DIR set_list.txt [more set lists] [--suffix _pos|_neg|_signed]"""
import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import nifti_io
args = sys.argv[1:]; suffix = ''
if '--suffix' in args: i = args.index('--suffix'); suffix = args[i + 1]; del args[i:i + 2]
atlas, roi, *lists = args
A, _ = nifti_io.load(atlas); A = np.rint(A).astype(int)
LAB = [4, 5, 6, 7, 9, 10, 15, 16, 17, 18, 19, 20]
masks = [(A == v) for v in LAB]
for m in masks: assert m.sum() > 50
sets = [l.strip() for f in lists for l in open(f) if l.strip()]
done = 0
for s in sets:
    f = f'{roi}/{s}/zstats{suffix}.nii.gz'
    if not os.path.exists(f): print('missing', s); continue
    Z, _ = nifti_io.load(f); assert Z.shape == A.shape, s
    vals = [float(Z[m].mean()) for m in masks]
    open(f'{roi}/{s}/sub.cortical_HO{suffix}.txt', 'w').write('\n'.join(f'{v:.6f}' for v in vals) + '\n'); done += 1
print(f'wrote sub.cortical_HO{suffix}.txt for {done} of {len(sets)} sets')
