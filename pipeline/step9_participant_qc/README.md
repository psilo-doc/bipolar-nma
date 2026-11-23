# Step 9 — participant-level quality control of the normative connectome (Supplementary Methods §11)

| Script | Does |
|---|---|
| `validate_two.sh`, `validate_variants.py` | Participant-level maps from `null_sca_participant.py` vs FSL `dual_regression` for the same seed set (r = 1.00000); group t vs `randomise`. |
| `t2z_fsl_probe.py` | Confirms FSL `T2z` is exact for large |t| and that `t2z_exact.py` reproduces it (Z = 59.22 at t = 145.6, df 427). |
| `check_all_subjects.sh`, `per_subject_check.py` | All 428 participants for one experiment against FSL (every r = 1.00000, including the four artefact-dominated participants). |
| `participant_qc_matrix.sh` | Whole-brain mean |Z| of every participant for 197 seed sets; `participant_qc_summary.csv` = median over seed sets of each participant's mean |Z| relative to the across-participant median (the statistic in §11; the four excluded participants lie at 13.6, 12.3, 8.0 and 4.1; no other above 2.2). |
| `make_figureS3_participant_qc.py` | Plot of the participant QC statistic (not included in the published supplement). |

The exclusion is applied in `../step8_relocated_seeds/combine_null.py --exclude` (N = 424; `ttoz` df 423) and the downstream tables are rebuilt by
`../step7_meta_analysis/01_extract_zstats/build_N424_inputs.py` + `RUN_N424.sh`.
