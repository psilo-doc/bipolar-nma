#!/usr/bin/env python3
"""
Revision-1 ALE tables and figures from a self-contained ALE run directory
(e.g. Rev1_Run_seed42), using the CORRECTED cluster reports produced by
report_clusters_fixed.py (columns: cluster, n_voxels, cluster_p_fwe, peak_z,
peak_x, peak_y, peak_z_mm, ale_at_peak).

Outputs (in <run>/tables_rev1 and <run>/figures_rev1):
  TableS2_clusters.csv        one row per significant cluster per analysis
  TableS3_analysis_summary.csv one row per analysis (k, foci, clusters, voxels,
                               min cluster p, peak z, exploratory flag k<17,
                               max single-study contribution to any cluster)
  Figure1_overall_cluster.{png,pdf}         thresholded overall map at the peak
  FigureS_subgroup_clusters.{png,pdf}       one panel per subgroup with >=1 cluster
  tables_rev1/README.txt       provenance (run dir, seed, input md5, date)

Usage (from the ALE run folder, venv active):
  python scripts/make_rev1_ale_tables_figure.py --run Rev1_Run_seed42
Options:
  --include-recruitment-mood   also report _MoodStateGroup (mood at recruitment);
                               off by default (Decision: predominant mood only)
  --no-contrib                 skip the per-study contribution computation (NiMARE)
"""
import argparse
import hashlib
import datetime as dt
from pathlib import Path

import numpy as np
import pandas as pd
import nibabel as nib
from scipy import ndimage

K_MIN = 17  # Eickhoff et al. 2016: below this, subgroup ALE is exploratory
P_CLUSTER = 0.05
VOXEL_MM3 = 8  # 2-mm isotropic

# analysis label, grouping column, level  (order = order in tables)
ANALYSES = [
    ("Overall (main analyses)", None, None, "ale_results_overall_mainonly/overall"),
    ("BD-I", "_BDTypeGroup123", "BD1", "ale_results_bdtype/_BDTypeGroup123/BD1"),
    ("BD-II", "_BDTypeGroup123", "BD2", "ale_results_bdtype/_BDTypeGroup123/BD2"),
    ("BD-I/II combined samples", "_BDTypeGroup123", "Combined", "ale_results_bdtype/_BDTypeGroup123/Combined"),
    ("BD-I (alt. grouping)", "_BDTypeGroupOther", "BD1", "ale_results_bdtype_other/_BDTypeGroupOther/BD1"),
    ("BD other/mixed (alt. grouping)", "_BDTypeGroupOther", "Other", "ale_results_bdtype_other/_BDTypeGroupOther/Other"),
    ("Age <40", "_Age40Group", "<40", "ale_results_age40/_Age40Group/<40"),
    ("Age >=40", "_Age40Group", ">=40", "ale_results_age40/_Age40Group/>=40"),
    ("Age 0-20", "_Age3Group", "0-20", "ale_results_age3/_Age3Group/0-20"),
    ("Age 21-40", "_Age3Group", "21-40", "ale_results_age3/_Age3Group/21-40"),
    ("Age >=40 (3-bin)", "_Age3Group", ">=40", "ale_results_age3/_Age3Group/>=40"),
    ("Predominantly euthymic", "_PredMoodGroup", "PredEuthymic", "ale_results_pred_mood/_PredMoodGroup/PredEuthymic"),
    ("Predominantly depressed", "_PredMoodGroup", "PredDepressed", "ale_results_pred_mood/_PredMoodGroup/PredDepressed"),
    ("Predominantly manic", "_PredMoodGroup", "PredMania", "ale_results_pred_mood/_PredMoodGroup/PredMania"),
    ("Mixed/combined mood", "_PredMoodGroup", "PredCombined", "ale_results_pred_mood/_PredMoodGroup/PredCombined"),
    # mood state at recruitment — reported only with --include-recruitment-mood
    ("Euthymic at recruitment", "_MoodStateGroup", "Euthymic", "ale_results_mood_state/_MoodStateGroup/Euthymic"),
    ("Depressed at recruitment", "_MoodStateGroup", "Depressed", "ale_results_mood_state/_MoodStateGroup/Depressed"),
    ("Manic/hypomanic at recruitment", "_MoodStateGroup", "Mania_Hypomania", "ale_results_mood_state/_MoodStateGroup/Mania_Hypomania"),
    ("Mood NR/combined at recruitment", "_MoodStateGroup", "NR_Combined", "ale_results_mood_state/_MoodStateGroup/NR_Combined"),
]


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def atlas_label(atlas_data, affine_inv, labels, xyz, max_mm=6.0, vox_mm=2.0):
    """Label at the peak voxel; if the resampled atlas has no label there, the
    nearest labelled voxel within max_mm is reported with its distance."""
    ijk = np.round(nib.affines.apply_affine(affine_inv, xyz)).astype(int)
    try:
        v = int(atlas_data[tuple(ijk)])
    except IndexError:
        return "outside atlas"
    if v > 0:
        return labels.get(v, f"id{v}")
    r = int(np.ceil(max_mm / vox_mm))
    sl = tuple(slice(max(0, c - r), c + r + 1) for c in ijk)
    block = atlas_data[sl]
    nz = np.argwhere(block > 0)
    if len(nz) == 0:
        return "unlabelled (none within %g mm)" % max_mm
    origin = np.array([c - max(0, c - r) for c in ijk])
    d = np.linalg.norm((nz - origin) * vox_mm, axis=1)
    j = int(np.argmin(d))
    if d[j] > max_mm:
        return "unlabelled (none within %g mm)" % max_mm
    v = int(block[tuple(nz[j])])
    return f"{labels.get(v, f'id{v}')} (nearest, {d[j]:.0f} mm)"


def sig_mask_for(run_dir):
    logp = nib.load(str(run_dir / "ale_logpmap_cluster_fwe_size.nii.gz"))
    m = logp.get_fdata() > -np.log10(P_CLUSTER)
    return logp, m


def contributions(coords, group_col, level, run_dir, sig_mask, labeled, n_cl):
    """Max single-study share of total MA within each significant cluster.
    Replicates the inclusion filter of 01_run_all_ale_main_and_subgroups.sh /
    run_ale_with_subgroups.py: main_analysis==1 for the overall, age and mood runs;
    subtype_analysis==1 (--use-subtype-only) for the two BD-subtype runs.
    Returns (dict cluster_id -> (share, study_id), n_studies)."""
    from nimare.dataset import Dataset
    from nimare.meta.kernel import ALEKernel

    flag = "subtype_analysis" if group_col in ("_BDTypeGroup123", "_BDTypeGroupOther") else "main_analysis"
    df = coords[pd.to_numeric(coords[flag], errors="coerce").fillna(0).astype(int).eq(1)]
    if group_col is not None:
        df = df[df[group_col].astype(str) == str(level)]
    df = df.dropna(subset=["x", "y", "z", "sample_size"])
    coords_dict = {}
    for sid, sub in df.groupby("study_id"):
        coords_dict[sid] = {"contrasts": {"1": {
            "coords": {"space": "mni152_2mm",
                       "x": sub["x"].astype(float).tolist(),
                       "y": sub["y"].astype(float).tolist(),
                       "z": sub["z"].astype(float).tolist()},
            "metadata": {"sample_sizes": [int(sub["sample_size"].iloc[0])]}}}}
    ds = Dataset(coords_dict)
    ids = [s.rsplit("-", 1)[0] for s in ds.ids]
    ma = ALEKernel().transform(ds, return_type="array")  # studies x masked voxels
    mask_idx = np.where(ds.masker.mask_img.get_fdata().astype(bool))
    out = {}
    for cl in range(1, n_cl + 1):
        in_cl = (labeled == cl)[mask_idx]
        per_study = ma[:, in_cl].sum(axis=1)
        tot = per_study.sum()
        if tot <= 0:
            out[cl] = (np.nan, "")
            continue
        j = int(np.argmax(per_study))
        out[cl] = (100.0 * per_study[j] / tot, ids[j])
    return out, len(coords_dict)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True, help="ALE run directory, e.g. Rev1_Run_seed42")
    ap.add_argument("--atlas", default="atlases/HCPMMP1_MNI152_2mm_resamp.nii.gz")
    ap.add_argument("--labels", default="atlases/HCPMMP1_labels.tsv")
    ap.add_argument("--lut", default="atlases/HCPMMP1_on_MNI152_ICBM2009a_nlin.txt",
                    help="full two-hemisphere HCP-MMP1 LUT (optional)")
    ap.add_argument("--include-recruitment-mood", action="store_true")
    ap.add_argument("--no-contrib", action="store_true")
    args = ap.parse_args()

    run = Path(args.run).resolve()
    tdir = run / "tables_rev1"; fdir = run / "figures_rev1"
    tdir.mkdir(exist_ok=True); fdir.mkdir(exist_ok=True)

    summary = pd.read_csv(run / "ale_all_runs_summary.csv")
    coords_path = run / "coordinates_for_nimare_with_subgroups.csv"
    coords = pd.read_csv(coords_path)
    for c in ["x", "y", "z"]:
        coords[c] = pd.to_numeric(coords[c], errors="coerce")

    atlas_img = nib.load(args.atlas)
    atlas_data = atlas_img.get_fdata().astype(int)
    affine_inv = np.linalg.inv(atlas_img.affine)
    lab = pd.read_csv(args.labels, sep="\t")
    labels = dict(zip(lab["roi_id"].astype(int), lab["roi_name"].astype(str)))
    # Full two-hemisphere LUT (FreeSurfer-style: "<id> <name> ..."); fills ids the TSV lacks (e.g. right hemisphere)
    lut_path = Path(args.lut)
    n_lut = 0
    if lut_path.exists():
        for line in lut_path.read_text().splitlines():
            t = line.split()
            if len(t) >= 2 and t[0].lstrip("-").isdigit():
                i = int(t[0])
                if i not in labels:
                    labels[i] = t[1]; n_lut += 1
        print(f"[INFO] LUT {lut_path.name}: {n_lut} extra labels loaded")
    else:
        print(f"[WARN] LUT not found at {lut_path}; right-hemisphere ids may be unlabelled")
    # mirrored fallback for ids offset by 1000/2000 relative to the TSV
    for i in sorted(set(int(v) for v in np.unique(atlas_data) if v > 0)):
        if i not in labels:
            for off in (1000, 2000):
                base = labels.get(i - off)
                if base:
                    labels[i] = ("R_" + base[2:] if base.startswith("L_") else "L_" + base[2:] if base.startswith("R_") else base) + " (mirrored id)"
                    break

    # Harvard-Oxford subcortical atlas for peaks outside the cortical atlas (optional)
    ho = None
    try:
        from nilearn import datasets as _ds
        _ho = _ds.fetch_atlas_harvard_oxford("sub-maxprob-thr25-2mm")
        ho_img = _ho.maps if hasattr(_ho.maps, "get_fdata") else nib.load(_ho.maps)
        ho = (ho_img.get_fdata().astype(int), np.linalg.inv(ho_img.affine), list(_ho.labels))
        print("[INFO] Harvard-Oxford subcortical atlas loaded for subcortical peaks")
    except Exception as e:
        print(f"[WARN] Harvard-Oxford subcortical atlas unavailable ({e}); subcortical peaks labelled by hand")

    def label_at(xyz):
        lbl = atlas_label(atlas_data, affine_inv, labels, xyz)
        if lbl.startswith("unlabelled") and ho is not None:
            ijk = np.round(nib.affines.apply_affine(ho[1], xyz)).astype(int)
            try:
                v = int(ho[0][tuple(ijk)])
                if v > 0:
                    return f"{ho[2][v]} (Harvard-Oxford subcortical)"
            except IndexError:
                pass
        return lbl

    s2_rows, s3_rows, panels = [], [], []
    for label, gcol, level, rel in ANALYSES:
        if gcol == "_MoodStateGroup" and not args.include_recruitment_mood:
            continue
        rd = run / rel
        if not (rd / "clusters_report.csv").exists():
            print(f"[SKIP] {label}: no clusters_report.csv at {rd}")
            continue
        srow = summary[summary["run_dir"].str.rstrip("/").str.endswith(rel)]
        if len(srow) != 1:
            print(f"[WARN] {label}: {len(srow)} summary rows matched {rel}")
        k = int(srow["n_studies"].iloc[0]) if len(srow) == 1 else np.nan
        n_foci = int(srow["n_foci"].iloc[0]) if len(srow) == 1 else np.nan
        n_iters = int(srow["n_iters"].iloc[0]) if len(srow) == 1 else np.nan

        cl = pd.read_csv(rd / "clusters_report.csv")
        cl = cl[cl["cluster_p_fwe"] < P_CLUSTER].copy()  # fixed reporter already thresholds; belt and braces
        logp_img, smask = sig_mask_for(rd)
        labeled, n_cl = ndimage.label(smask)
        if n_cl != len(cl):
            print(f"[WARN] {label}: {n_cl} connected components in logp map vs {len(cl)} rows in clusters_report.csv")

        # map report rows to connected components by peak voxel
        zimg = nib.load(str(rd / "ale_zmap.nii.gz"))
        comp_of_row = {}
        for i, r in cl.iterrows():
            ijk = np.round(nib.affines.apply_affine(np.linalg.inv(zimg.affine),
                                                    [r.peak_x, r.peak_y, r.peak_z_mm])).astype(int)
            comp_of_row[i] = int(labeled[tuple(ijk)])

        contrib = {}
        if not args.no_contrib and n_cl > 0:
            contrib, k_check = contributions(coords, gcol, level, rd, smask, labeled, n_cl)
            if k_check != k:
                print(f"[WARN] {label}: contribution filter gives {k_check} studies, summary says {k}")

        exploratory = (k < K_MIN) if not np.isnan(k) else False
        for i, r in cl.iterrows():
            comp = comp_of_row[i]
            share, who = contrib.get(comp, (np.nan, ""))
            s2_rows.append({
                "Analysis": label, "k (experiments)": k, "Exploratory (k<17)": "yes" if exploratory else "",
                "Cluster": int(r.cluster), "Extent (voxels)": int(r.n_voxels),
                "Extent (mm3)": int(r.n_voxels) * VOXEL_MM3,
                "Cluster-level FWE p": round(float(r.cluster_p_fwe), 4),
                "Peak z (uncorrected)": round(float(r.peak_z), 2),
                "Peak x": int(r.peak_x), "Peak y": int(r.peak_y), "Peak z (mm)": int(r.peak_z_mm),
                "ALE at peak": round(float(r.ale_at_peak), 4),
                "HCP-MMP1 label at peak": label_at([r.peak_x, r.peak_y, r.peak_z_mm]),
                "Max single-study contribution (%)": round(share, 1) if not np.isnan(share) else "",
                "Most influential study": who,
            })
        s3_rows.append({
            "Analysis": label, "k (experiments)": k, "Foci": n_foci, "Permutations": n_iters,
            "Exploratory (k<17)": "yes" if exploratory else "",
            "Significant clusters": int(len(cl)),
            "Significant voxels": int(smask.sum()),
            "Min cluster-level FWE p": (round(float(cl.cluster_p_fwe.min()), 4) if len(cl) else ""),
            "Peak z (uncorrected)": (round(float(cl.peak_z.max()), 2) if len(cl) else ""),
            "Max single-study contribution (%)": (round(max(v[0] for v in contrib.values()), 1)
                                                  if contrib else ""),
        })
        if len(cl) and rel != "ale_results_overall_mainonly/overall":
            panels.append((label, k, exploratory, rd, cl))

    s2 = pd.DataFrame(s2_rows); s3 = pd.DataFrame(s3_rows)
    s2.to_csv(tdir / "TableS2_clusters.csv", index=False)
    s3.to_csv(tdir / "TableS3_analysis_summary.csv", index=False)
    print("\n=== Table S3 ===\n", s3.to_string(index=False))
    print("\n=== Table S2 ===\n", s2.to_string(index=False))

    # ---------- figures ----------
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from nilearn import plotting, image, datasets

    bg = datasets.load_mni152_template(resolution=1)
    CMAP = "hot"
    Z_FORM = 3.09  # cluster-forming threshold p<.001 (one-sided z)

    def thresholded_z(rd):
        _, m = sig_mask_for(rd)
        z = nib.load(str(rd / "ale_zmap.nii.gz"))
        return image.new_img_like(z, z.get_fdata() * m)

    def panel(zt, pk, title, fig, axes_ortho, axes_slices, vmax):
        plotting.plot_stat_map(zt, bg_img=bg, cut_coords=pk, display_mode="ortho",
                               threshold=Z_FORM, vmax=vmax, cmap=CMAP, colorbar=True,
                               draw_cross=False, black_bg=True, annotate=True, dim=0,
                               figure=fig, axes=axes_ortho, title=title)
        if axes_slices is not None:
            cuts = [pk[2] - 8, pk[2] - 4, pk[2], pk[2] + 4, pk[2] + 8]
            plotting.plot_stat_map(zt, bg_img=bg, cut_coords=cuts, display_mode="z",
                                   threshold=Z_FORM, vmax=vmax, cmap=CMAP, colorbar=False,
                                   draw_cross=False, black_bg=True, annotate=True, dim=0,
                                   figure=fig, axes=axes_slices)

    ov = run / "ale_results_overall_mainonly/overall"
    ovcl = pd.read_csv(ov / "clusters_report.csv")
    peak = (int(ovcl.peak_x[0]), int(ovcl.peak_y[0]), int(ovcl.peak_z_mm[0]))
    zthr = thresholded_z(ov)
    vmax = float(np.nanmax(zthr.get_fdata()))
    k_ov = int(s3.iloc[0]["k (experiments)"])
    fig = plt.figure(figsize=(11, 6.5), facecolor="black")
    ax1 = fig.add_axes([0.02, 0.50, 0.96, 0.46]); ax2 = fig.add_axes([0.02, 0.02, 0.96, 0.42])
    panel(zthr, peak, f"Overall ALE (k={k_ov}): {int(ovcl.n_voxels[0])} voxels, cluster-level FWE p={ovcl.cluster_p_fwe[0]:.4f}, "
                      f"peak z={ovcl.peak_z[0]:.2f} at {peak}", fig, ax1, ax2, vmax)
    fig.savefig(fdir / "Figure1_overall_cluster.png", dpi=300, facecolor="black")
    fig.savefig(fdir / "Figure1_overall_cluster.pdf", facecolor="black")
    plt.close(fig)
    # white-background variant (journal may prefer)
    fig = plt.figure(figsize=(11, 3.2))
    plotting.plot_stat_map(zthr, bg_img=bg, cut_coords=peak, display_mode="ortho", threshold=Z_FORM,
                           vmax=vmax, cmap="autumn_r", colorbar=True, draw_cross=False, black_bg=False,
                           figure=fig, title=f"Overall ALE (k={k_ov}), cluster-level FWE p<.05; peak z={ovcl.peak_z[0]:.2f} at {peak}")
    fig.savefig(fdir / "Figure1_overall_cluster_white.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    # glass brain companion
    fig = plt.figure(figsize=(11, 3.2))
    plotting.plot_glass_brain(zthr, threshold=Z_FORM, colorbar=True, cmap="autumn_r", vmax=vmax,
                              display_mode="lzry", figure=fig, title="Overall ALE, cluster-level FWE p<.05")
    fig.savefig(fdir / "Figure1_overall_glass.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    if panels:
        n = len(panels)
        fig = plt.figure(figsize=(11, 3.2 * n), facecolor="black")
        for i, (label, k, expl, rd, cl) in enumerate(panels):
            zt = thresholded_z(rd)
            vm = float(np.nanmax(zt.get_fdata()))
            top = 1 - i / n; h = 1 / n
            ax = fig.add_axes([0.02, top - h * 0.92, 0.96, h * 0.84])
            pk = (int(cl.peak_x.iloc[0]), int(cl.peak_y.iloc[0]), int(cl.peak_z_mm.iloc[0]))
            ttl = (f"{label} (k={k}){' — exploratory, k<17' if expl else ''}: {len(cl)} cluster(s), "
                   f"peak z={cl.peak_z.max():.2f} at {pk}")
            panel(zt, pk, ttl, fig, ax, None, vm)
        fig.savefig(fdir / "FigureS_subgroup_clusters.png", dpi=300, facecolor="black")
        fig.savefig(fdir / "FigureS_subgroup_clusters.pdf", facecolor="black")
        plt.close(fig)

    (tdir / "README.txt").write_text(
        f"Generated {dt.datetime.now():%Y-%m-%d %H:%M} by scripts/make_rev1_ale_tables_figure.py\n"
        f"Run directory: {run}\nInput coordinates: {coords_path.name} md5 {md5(coords_path)}\n"
        f"Cluster threshold: cluster-forming p<.001 (run), cluster-level FWE p<{P_CLUSTER} on "
        f"ale_logpmap_cluster_fwe_size.nii.gz; peak z and coordinates from ale_zmap.nii.gz (uncorrected).\n"
        f"Exploratory rule: k<{K_MIN} experiments (Eickhoff et al. 2016).\n"
        f"Recruitment-mood analyses included: {args.include_recruitment_mood}\n"
        f"Max single-study contribution: study's share of summed ALE modelled-activation within the cluster.\n")
    print(f"\n[OK] Tables -> {tdir}\n[OK] Figures -> {fdir}")


if __name__ == "__main__":
    main()
