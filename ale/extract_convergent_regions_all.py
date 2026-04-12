#!/usr/bin/env python3
"""
Extract convergent regions for all subgroup analyses.
Reads the ROI extraction CSVs and creates a summary showing which regions
show convergence (mean_z > 0) for each analysis.
"""

import pandas as pd
from pathlib import Path

def main():
    # Determine project root
    script_dir = Path(__file__).resolve().parent
    root = script_dir.parent

    # Find all ROI extraction files (recursive glob to catch nested subgroup dirs)
    roi_files = list(root.glob("ale_results_*/**/ale_HCPMMP1_meanz.csv"))

    # Collect convergent regions for each analysis
    results = []

    for roi_file in sorted(roi_files):
        # Read ROI data
        df = pd.read_csv(roi_file)

        # Get metadata
        run_dir = df['run_dir'].iloc[0] if 'run_dir' in df.columns else roi_file.parent.name
        run_type = df['run_type'].iloc[0] if 'run_type' in df.columns else ''
        subgroup_col = df['subgroup_col'].iloc[0] if 'subgroup_col' in df.columns else ''
        subgroup_level = df['subgroup_level'].iloc[0] if 'subgroup_level' in df.columns else ''

        # Filter to regions with convergence (mean_z > 0)
        convergent = df[df['mean_z'] > 0].copy()

        if len(convergent) > 0:
            # Sort by mean_z descending
            convergent = convergent.sort_values('mean_z', ascending=False)

            for _, row in convergent.iterrows():
                results.append({
                    'ale_root': str(roi_file.parent.parent.name),
                    'run_dir': str(roi_file.parent.name),
                    'run_type': run_type,
                    'subgroup_col': subgroup_col,
                    'subgroup_level': subgroup_level,
                    'roi_name': row['roi_name'],
                    'mean_z': row['mean_z'],
                    'n_voxels': row['n_voxels'] if 'n_voxels' in row else ''
                })

    # Create dataframe
    results_df = pd.DataFrame(results)

    # Save
    out_path = root / "convergent_regions_all.csv"
    results_df.to_csv(out_path, index=False)
    print(f"[OK] Wrote {len(results_df)} convergent regions to: {out_path}")

    # Print summary
    if len(results_df) > 0:
        print("\nSummary by analysis:")
        summary = results_df.groupby(['ale_root', 'run_dir']).size().reset_index(name='n_regions')
        for _, row in summary.iterrows():
            print(f"  {row['ale_root']}/{row['run_dir']}: {row['n_regions']} regions")
    else:
        print("\nNo convergent regions found in any analysis.")

if __name__ == "__main__":
    main()
