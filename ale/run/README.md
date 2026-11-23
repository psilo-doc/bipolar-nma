# ale/run — ALE execution scripts (NiMARE 0.2.2, Python 3.12), as run on the analysis workstation

- `01_run_all_ale_main_and_subgroups.sh` — master script: overall ALE (main_analysis == 1), main-analysis subgroups (age, mood), subtype-analysis subgroups (BD type); input `data/ale_input_coordinates_for_nimare_with_subgroups.csv` (dataset v2; MD5 34e06f9e…, guarded in the script); seed 42; 10,000 Monte-Carlo iterations; cluster-forming p < .001, cluster-level FWE p < .05.
- `run_ale_with_subgroups.py`, `run_ale.py` — the NiMARE ALE runner used by the master script.
- `summarize_ale_runs.py` — collates `run_summary.csv` across runs (`ale_all_runs_summary.csv`, read by `../make_rev1_ale_tables_figure.py`).
- `extract_ale_to_atlas_all_runs.py`, `extract_all_ale_to_atlas.sh` — mean ALE z per HCP-MMP1 ROI (input to the NOS sensitivity regression, `../nos_sensitivity_ale_fixed.py`).
- The ALE input CSV is built by `../../inputs_v2/make_nimare_coords_v2.py`.
- Cluster reporting and Tables S2–S3 / Figure 1: `../make_rev1_ale_tables_figure.py` (reads NiMARE's cluster-level FWE map and thresholds it at P < .05).

Table/figure scripts from the original submission (`create_table*.py`, `create_*_figures.py`, `make_ale_figures.py`) are not included; Tables S2–S3 and Figure 1 are produced by `../make_rev1_ale_tables_figure.py`.
