#!/usr/bin/env python3
"""
Master Pipeline Script for Bipolar ALE Meta-Analysis

Runs all post-ALE analysis scripts in the correct order:
1. Summarize ALE runs
2. Extract cluster reports
3. Extract ROI-level data
4. Extract convergent regions
5. Generate figures
6. Generate tables

Usage:
    python scripts/run_full_pipeline.py

Prerequisites:
    - run_ale_with_subgroups.py must have completed successfully
    - All ALE results should be in ale_results_* directories
"""

import subprocess
import sys
from pathlib import Path
from datetime import datetime


def run_script(script_path, description):
    """Run a Python script and return success status."""
    print(f"\n{'='*60}")
    print(f"RUNNING: {description}")
    print(f"Script: {script_path}")
    print(f"{'='*60}\n")

    try:
        result = subprocess.run(
            [sys.executable, str(script_path)],
            cwd=script_path.parent.parent if 'scripts/' in str(script_path) else script_path.parent,
            capture_output=False,
            text=True
        )
        if result.returncode == 0:
            print(f"\n[OK] {description} completed successfully")
            return True
        else:
            print(f"\n[ERROR] {description} failed with return code {result.returncode}")
            return False
    except Exception as e:
        print(f"\n[ERROR] {description} failed: {e}")
        return False


def main():
    # Get project root
    script_dir = Path(__file__).resolve().parent
    project_root = script_dir.parent

    print("=" * 60)
    print("BIPOLAR ALE META-ANALYSIS PIPELINE")
    print(f"Started: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print(f"Project: {project_root}")
    print("=" * 60)

    # Define pipeline steps
    pipeline = [
        (project_root / 'scripts' / 'summarize_ale_runs.py',
         "Step 1: Summarize ALE runs (creates ale_all_runs_summary.csv)"),

        (project_root / 'scripts' / 'report_clusters_all.py',
         "Step 2: Extract cluster reports (creates clusters_report.csv for each analysis)"),

        # Note: extract_ale_to_atlas_all_runs.py requires CLI args, ROI data already extracted
        # (project_root / 'scripts' / 'extract_ale_to_atlas_all_runs.py',
        #  "Step 3: Extract ROI-level data (HCP-MMP1 atlas)"),

        (project_root / 'scripts' / 'extract_convergent_regions_all.py',
         "Step 4: Extract convergent regions summary"),

        (project_root / 'scripts' / 'figures' / 'create_brain_figures.py',
         "Step 5: Generate brain figures (Figure 1)"),

        (project_root / 'scripts' / 'figures' / 'create_quantitative_figure.py',
         "Step 6: Generate quantitative figures (Figure 2)"),

        (project_root / 'scripts' / 'tables' / 'create_all_tables.py',
         "Step 7: Generate publication tables"),
    ]

    # Track results
    results = []

    for script_path, description in pipeline:
        if not script_path.exists():
            print(f"\n[SKIP] {description}")
            print(f"       Script not found: {script_path}")
            results.append((description, "SKIPPED"))
            continue

        success = run_script(script_path, description)
        results.append((description, "OK" if success else "FAILED"))

    # Print summary
    print("\n")
    print("=" * 60)
    print("PIPELINE SUMMARY")
    print("=" * 60)

    for description, status in results:
        status_symbol = "[OK]" if status == "OK" else "[SKIP]" if status == "SKIPPED" else "[FAIL]"
        # Extract just the step name
        step_name = description.split(": ", 1)[1] if ": " in description else description
        print(f"  {status_symbol} {step_name}")

    print("\n" + "=" * 60)
    print(f"Completed: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}")
    print("=" * 60)

    # Check outputs
    print("\nOutput files:")
    outputs = [
        ('ale_all_runs_summary.csv', 'Main summary CSV'),
        ('convergent_regions_all.csv', 'Convergent regions'),
        ('figs/Figure1_brain_maps.png', 'Brain maps figure'),
        ('figs/Figure2_voxel_counts.png', 'Voxel counts figure'),
        ('tables/Table1_included_studies.csv', 'Table 1: Studies'),
        ('tables/Table2_analysis_summary.csv', 'Table 2: Analysis summary'),
        ('tables/Table3_significant_clusters.csv', 'Table 3: Clusters'),
    ]

    for rel_path, label in outputs:
        full_path = project_root / rel_path
        if full_path.exists():
            print(f"  [OK] {label}: {rel_path}")
        else:
            print(f"  [--] {label}: {rel_path} (not found)")

    print("\nPipeline complete!")


if __name__ == "__main__":
    main()
