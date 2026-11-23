#!/usr/bin/env python3
"""Configuration-preserving random-seed null, generated on the cluster (numpy/scipy only).
For one realisation r: every real seed mask SCA_ROIS/<study>/all_peaks.nii.gz is relocated as a rigid body
(random L-R reflection p=.5; rotation 0-360 deg about the vertical axis with +/-30 deg tilts; random translation
of the centroid, N(brain centre, 9 voxels)); voxels rasterised by inverse nearest-neighbour mapping (volume preserved to +/-10%). Accepted when the share of voxels inside the cerebral brain mask is within 3 points of the real mask's own share and the
GM(>=10%) share within 10 points (tier 1: full rotation, 1500 tries; tier 2: +/-60 deg yaw, +/-15 deg tilt; tier 3 (>3000):
reflection+translation only with 10/20-point tolerances).
usage: make_cfg_null_seeds_trillium.py r SCA_ROIS_DIR study_list.txt cerebral_mask.nii.gz gm_mask.nii.gz OUT_DIR
"""
import sys, os, os, numpy as np
from scipy.spatial.transform import Rotation as Rot
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import nifti_io
r, roi, listf, cereb_f, gm_f, out = sys.argv[1:7]; r = int(r)
studies = [l.strip() for l in open(listf) if l.strip()]
only = set(l.strip() for l in open(sys.argv[7]) if l.strip()) if len(sys.argv) > 7 else None   # v2: relocate only these studies; the list index i (RNG seed) is unchanged
cereb, hdr = nifti_io.load(cereb_f); cereb = cereb > 0; gm = nifti_io.load(gm_f)[0] > 0
shape = np.array(cereb.shape); centre_brain = np.argwhere(cereb).mean(0)
rows = ['set,realisation,study_id,vox_real,vox_null,gm_frac_real,gm_frac_null,in_real,in_null,tries,reflected,rot_tier,relaxed']
for i, s in enumerate(studies):
    rng = np.random.default_rng(300000 + 1000 * r + i)
    if not os.path.exists(f'{roi}/{s}/all_peaks.nii.gz'): print('missing (excluded at dataset v2), skipped', s); continue
    if only is not None and s not in only: continue   # v2: keeps index i for the RNG seed
    m = nifti_io.load(f'{roi}/{s}/all_peaks.nii.gz')[0] > 0; vox = np.argwhere(m).astype(float); n0 = len(vox)
    if n0 == 0: print('empty mask', s); continue
    gm0 = gm[m].mean(); in0 = cereb[m].mean(); c0 = vox.mean(0)
    accepted = None; tries = 0
    while accepted is None and tries < 4000:
        tries += 1; relax = tries > 3000
        refl = np.array([-1.0 if rng.random() < 0.5 else 1.0, 1.0, 1.0])
        if tries <= 1500:   rot = Rot.from_euler('zxy', [rng.uniform(0, 360), rng.uniform(-30, 30), rng.uniform(-30, 30)], degrees=True).as_matrix()
        elif tries <= 3000: rot = Rot.from_euler('zxy', [rng.uniform(-60, 60), rng.uniform(-15, 15), rng.uniform(-15, 15)], degrees=True).as_matrix()
        else:               rot = np.eye(3)                                               # reflection + translation only
        thr_in = max(0.0, in0 - (0.10 if relax else 0.03))                                  # inside-brain share relative to the real mask
        target = centre_brain + rng.normal(0, 9, 3)
        fwd = (vox - c0) * refl @ rot.T + target                                            # forward-mapped voxel centres (pre-check only)
        lo = np.floor(fwd.min(0)).astype(int) - 1; hi = np.ceil(fwd.max(0)).astype(int) + 1
        if np.any(lo < 0) or np.any(hi >= shape): continue
        pc = np.rint(fwd).astype(int)
        if cereb[pc[:, 0], pc[:, 1], pc[:, 2]].mean() < thr_in: continue
        # inverse-mapping rasterisation (volume preserving): every grid voxel in the box whose centre maps back into the source mask
        gx, gy, gz = np.meshgrid(np.arange(lo[0], hi[0] + 1), np.arange(lo[1], hi[1] + 1), np.arange(lo[2], hi[2] + 1), indexing='ij')
        G = np.stack([gx.ravel(), gy.ravel(), gz.ravel()], 1).astype(float)
        src = np.rint(((G - target) @ rot) * refl + c0).astype(int)                        # inverse: rot.T^-1 = rot ; refl^-1 = refl
        okb = np.all((src >= 0) & (src < shape), 1)
        hit = np.zeros(len(G), bool); hit[okb] = m[src[okb, 0], src[okb, 1], src[okb, 2]]
        uniq = G[hit].astype(int)
        if not (0.90 * n0 <= len(uniq) <= 1.10 * n0): continue
        inside = cereb[uniq[:, 0], uniq[:, 1], uniq[:, 2]]
        if inside.mean() < thr_in: continue
        if abs(gm[uniq[:, 0], uniq[:, 1], uniq[:, 2]].mean() - gm0) > (0.20 if relax else 0.10): continue
        accepted = uniq
    if accepted is None: print('FAILED', s, r, flush=True); continue
    new = np.zeros(cereb.shape, np.uint8); new[accepted[:, 0], accepted[:, 1], accepted[:, 2]] = 1
    name = f'NULLC{r}_{s}'; os.makedirs(f'{out}/{name}', exist_ok=True)
    nifti_io.save(f'{out}/{name}/all_peaks.nii.gz', new, hdr, dtype=np.uint8)
    rows.append(f'{name},{r},{s},{n0},{new.sum()},{gm0:.3f},{gm[new > 0].mean():.3f},{in0:.3f},{cereb[new > 0].mean():.3f},{tries},{int(refl[0] < 0)},{1 if tries <= 1500 else 2 if tries <= 3000 else 3},{int(relax)}')
open(f'{out}/manifest_r{r}.csv', 'w').write('\n'.join(rows) + '\n'); print(f'realisation {r}: {len(rows) - 1} sets', flush=True)
