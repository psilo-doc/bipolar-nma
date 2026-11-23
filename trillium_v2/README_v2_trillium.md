# Dataset v2 — Trillium tree (built on the Mac, 17 Nov 2026)

Contents: `SCA_ROIS_v2/<set>/all_peaks.nii.gz` (119 real seed sets, v2), `SCA_ROIS_v2_alt/<set>/all_peaks.nii.gz` (50 CT seed-extent sets: `_4mm`, `_parcel`),
`scripts/` (participant SCA, combine, parcellation with ROI/df arguments, relocated-seed generator with skip-missing, HO read-out, control check, three SLURM jobs),
`lists/` (study_list_v2.txt, alt_list_v2.txt, excluded4.txt). `CHECKSUMS_v2_tree.md5` covers every file.

Upload: `rsync -av --checksum v2_trillium_2026-11-17/ trillium:/scratch/USERNAME/bipolar_network_meta_analysis/v2/` then `rsync ... --dry-run` must list nothing.
Submit: `cd /scratch/USERNAME/bipolar_network_meta_analysis/v2/scripts; j1=$(sbatch --parsable v2_seeds_sca.sh); j2=$(sbatch --parsable --dependency=afterok:$j1 v2_parcellate.sh); sbatch --dependency=afterok:$j2 v2_pack.sh`
Back: `v2/v2_readouts_<date>.tgz` → Mac `00_raw_data/SCA_ROIS_v2_readouts/`.
Run scope: only the changed seed sets (lists/run_real.txt: 28 changed + 3 unchanged controls; run_alt.txt: 20 changed + 1 control) and their 620 relocations = 672 sets.
Unchanged sets reuse their v1 N = 424 read-outs, which job 3 copies into this tree (lists/reuse_real.txt, reuse_alt.txt); their v1 relocations are identical because the RNG is keyed to the index in studies_125.txt.
Stop conditions: relocated set count ≠ 620; a participant chunk without "saved"; control check FAILURES non-empty; any real set with N < 400.
