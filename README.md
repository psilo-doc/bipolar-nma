# bipolar-nma — code for *Structural brain abnormalities in bipolar disorder converge within large-scale networks across mood states and age*

*Nature Mental Health* (revision 1, November 2026; package v9, 23 November 2026; dataset v2). Pre-registered protocol: PROSPERO CRD42023413964 (*BJPsych Open* 2023;9:e178).

This repository contains every script used to produce the results in the manuscript, from reported coordinates to the tables, together with the derived data needed to reproduce the meta-analytic stage without access to the Human Connectome Project data. It replaces the repository deposited with the original submission, which contained only the final meta-analysis step.

## Layout

| Folder | Contents | Supplementary Methods |
|---|---|---|
| `pipeline/step2_extract_allpeaks/` | Seed masks: 4-mm spheres at reported MNI peaks (`MNI_extraction/`), 8-mm spheres at Desikan–Killiany parcel centroids and Harvard–Oxford thalamus labels for cortical-thickness studies (`ct_extraction/`, R + FSL), 4-mm / full-parcel sensitivity seeds | §7.1 |
| `pipeline/step3_dual_regression/` | FSL `dual_regression <seed> 0 -1 0 …` per HCP participant, SLURM wrappers (the revised analysis recomputes the same regressions with `step8_relocated_seeds/null_sca_participant.py` on the 424 participants retained after the quality control of §11) | §7.2–7.3 |
| `pipeline/step4_randomise/` | `randomise -1 -T -n 5000` on the merged participant maps | §7.4 |
| `pipeline/step5_group_analysis/` | `fslmerge` of participant Z-maps; thresholded/binarised maps (descriptive only) | §7.4 |
| `pipeline/step6_parcellation/` | `|t|` → `ttoz` (df 427 submitted; 423 revised) → Z; positive, negative and signed variants; `mri_vol2surf` + `mri_segstats` with HCP-MMP1 and Yeo-7 annotations; subcortical read-out with the Harvard–Oxford atlas (`fix_subcortical_columns_HO.py`) | §7.5–7.6 |
| `pipeline/step7_meta_analysis/01_extract_zstats/` | Tabulate per-study region values; **`fix_subcortical_columns_HO.py`** (corrected subcortical read-out); **`build_N424_inputs.py`** + **`RUN_N424.sh`** (rebuild the merged tables from the N = 424 parcellation and re-run step 7 and the revision analyses) | §7.6, §11 |
| `pipeline/step7_meta_analysis/02_merge_clinical/` | Join region values with clinical and quality (NOS) data | §8.1 |
| `pipeline/step7_meta_analysis/03_meta_analysis/` | `cbnm_meta_v2_thal.py`: pooled means, bootstrap CIs, subgroup means (Tables 1–2), leave-one-out, Egger, NOS-adjusted analysis, meta-regression (as submitted) | §8.1–8.4 |
| `pipeline/step7_meta_analysis/04_revision/` | Revision analyses: `B` between-network mixed model (Table S4); `C` seed extent (Table S5; `C_build_alt_inputs.py` for the 4-mm / full-parcel runs); `D` Table 3 permutation inference incl. seed- and age-adjusted models (Tables 3, S7); `D2` global (mean-across-regions) contrasts (Tables 3, S7); `E` connectivity sign (Table S6); `G` heterogeneity, univariable/multivariable meta-regression, hemisphere, protocol-planned subgroups (Tables S6, S8, S9); `RUN_ALL_REVISION.sh`; `RUN_SUBCORTICAL_FIX.sh` | §8.5–8.8 |
| `pipeline/step8_relocated_seeds/` | Comparison with randomly relocated seeds: rigid-body relocation of each study's seed set within grey matter (20 per study), matrix implementation of dual regression + one-sample group test (validated against FSL), parcellation, analysis scripts (Tables S12–S13; Figure 3) | §10 |
| `pipeline/step9_participant_qc/` | Validation of the matrix implementation against FSL; participant-level QC statistic that identified the four excluded HCP participants | §11 |
| `ale/` | ALE reporting from NiMARE output (`make_rev1_ale_tables_figure.py`: Tables S2–S3, Figure 1, single-study contributions) and the NOS sensitivity regression on the ALE map (`nos_sensitivity_ale_fixed.py`); the ALE run scripts are in `ale/run/` (NiMARE 0.2.2; see `requirements.txt`) | §6 |
| `inputs_v2/` | Dataset v2 input builders: `seeds_v2.py` (seed masks from the extracted coordinates and labels), `verify_v2_seeds.py` (geometric and cross-file checks of the seeds), `make_nimare_coords_v2.py` (ALE input), `make_v2_lists.py` (cluster set lists) | §3, §7.1 |
| `trillium_v2/` | SLURM scripts and set lists used to recompute the changed seed sets and their relocations on Trillium (identity controls on unchanged sets) | §7, §10 |
| `figures_v2/` | Figures 2 and 3 from the v2 result files | — |
| `atlases/` | Harvard–Oxford subcortical atlas used for the subcortical read-out | — |
| `data/` | Dataset v2 (106 studies / 119 contrasts). Derived data sufficient to reproduce step 7 and the ALE: merged study × region tables (combined, positive, negative, signed; N = 424) and the 4-mm / full-parcel sensitivity tables; seed volumes, reported coordinates (incl. the ten thalamic peaks re-extracted after the thalamus-inclusion decision) and the ALE input file | — |

`CHECKSUMS.md5` lists MD5 sums for the atlases and data files. `data/relocation_manifest_2380.csv` and `data/per_set_N_v2.csv` document the relocated seed sets and participant counts. The ALE input file (`data/ale_input_coordinates_for_nimare_with_subgroups.csv`, MD5 34e06f9e…) is the file that produced every ALE result in the paper; `…_nos.csv` is the same file with the NOS total appended, read by the NOS sensitivity regression.

## Paths

Scripts that were run on a workstation refer to the project tree through `${PROJECT_ROOT}` (the folder holding `00_raw_data/`, `02_peak_outputs/`, `03_final_results/`; its parent is `${RESEARCH_DIR}`), and the cluster scripts to `/scratch/USERNAME/…` and `USERNAME@<cluster>`; set these before running. The meta-analytic stage (`pipeline/step7_meta_analysis/`) takes its inputs from `data/` and needs no imaging data.

## Reproducing the results

**Meta-analytic stage (no imaging data needed).** From the repository root, with the Python environment below:

```
cd pipeline/step7_meta_analysis/03_meta_analysis
python3 cbnm_meta_v2_thal.py --input ../../../data/merged_zstats_clinical_with_thal.csv --outdir ../../../results/combined --loso --nos-sensitivity
# repeat with _pos / _neg / _signed
cd ../04_revision
python3 D_table3_permutation.py --input ../../../data/merged_zstats_clinical_with_thal.csv --seed-volume ../../../data/seed_volume_by_study.csv --outdir ../../../results/revision_D_table3 --n-perm 100000 --seed 42
python3 D2_global_contrast.py  --input ../../../data/merged_zstats_clinical_with_thal.csv --seed-volume ../../../data/seed_volume_by_study.csv --outdir ../../../results/revision_D_table3 --n-perm 100000 --seed 42
python3 B_between_network.py   --input ../../../data/merged_zstats_clinical_with_thal.csv --outdir ../../../results/revision_B_between_network --n-boot 10000
python3 C_seed_extent.py       --input ../../../data/merged_zstats_clinical_with_thal.csv --seed-volume ../../../data/seed_volume_by_study.csv --outdir ../../../results/revision_C_seed_extent --n-boot 10000
python3 E_direction.py         --combined ../../../data/merged_zstats_clinical_with_thal.csv --pos ../../../data/merged_zstats_clinical_with_thal_pos.csv --neg ../../../data/merged_zstats_clinical_with_thal_neg.csv --signed ../../../data/merged_zstats_clinical_with_thal_signed.csv --outdir ../../../results/revision_E_direction --n-boot 10000
python3 G_heterogeneity_metareg.py --input ../../../data/merged_zstats_clinical_with_thal.csv --seed-volume ../../../data/seed_volume_by_study.csv --outdir ../../../results/revision_G_heterogeneity --n-perm 100000 --n-boot 10000
```

All permutation and bootstrap procedures are seeded (ALE: 42; permutation: 42, with a per-contrast generator derived from the seed; bootstrap: 7) and reproduce exactly on re-run.

**Imaging stage.** Steps 2–6 were run on the SciNet Trillium cluster (University of Toronto) with FSL 6.0.4 (dual regression, randomise, ttoz) and FreeSurfer 7.4.1 / FSL 6.0.7.7 (surface projection and parcellation) against the unrelated HCP Young Adult participants' (424 after the participant-level quality control of §11; steps 8–9 as described in their READMEs) `rfMRI_REST1_LR_hp2000_clean.nii.gz` (MNI152 2 mm, ICA-FIX). HCP data require a data-use agreement (https://www.humanconnectome.org). Paths in these scripts are site-specific and are left as run.

## Software

Python 3.12; NiMARE 0.2.2 (ALE); NumPy, pandas, SciPy, statsmodels, nibabel, nilearn 0.10.2 (figures). Exact versions: `requirements.txt` (pip freeze of the analysis environment). R 4.x with `oro.nifti`/`RNifti` for the cortical-thickness seed scripts.

## Relation to the original deposit

This repository replaces the one deposited with the original submission, which contained only the final meta-analysis step, and reproduces the analysis reported in the revised manuscript (dataset v2, N = 424 connectome participants). Changes to the data and analyses between submission and revision are described in the response to reviewers.

## Citation and licence

Please cite the paper and the Zenodo archive of this repository (DOI to be added). Code is released under the MIT licence; the Harvard–Oxford atlas is redistributed under the FSL licence.
