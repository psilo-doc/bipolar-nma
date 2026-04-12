#!/usr/bin/env python3
"""
Run cluster extraction for all ALE analyses.

Finds all ale_zmap_cluster_fwe_size.nii.gz files and extracts cluster reports.
"""

import subprocess
import sys
from pathlib import Path


def main():
    # Get project root
    script_dir = Path(__file__).resolve().parent
    project_root = script_dir.parent

    # Find all cluster FWE z-maps
    zmaps = list(project_root.glob('ale_results_*/*/ale_zmap_cluster_fwe_size.nii.gz'))
    zmaps += list(project_root.glob('ale_results_*/*/*/ale_zmap_cluster_fwe_size.nii.gz'))

    print(f"Found {len(zmaps)} z-maps to process")

    report_script = script_dir / 'report_clusters.py'

    for zmap in sorted(set(zmaps)):
        out_csv = zmap.parent / 'clusters_report.csv'

        # Skip if already exists
        if out_csv.exists():
            print(f"[SKIP] Already exists: {out_csv.relative_to(project_root)}")
            continue

        print(f"[RUN] Processing: {zmap.relative_to(project_root)}")

        try:
            result = subprocess.run(
                [sys.executable, str(report_script), '--zmap', str(zmap), '--out', str(out_csv)],
                capture_output=True,
                text=True
            )
            if result.returncode == 0:
                print(f"  [OK] Created: {out_csv.relative_to(project_root)}")
            else:
                print(f"  [ERROR] {result.stderr}")
        except Exception as e:
            print(f"  [ERROR] {e}")

    print("\nDone!")


if __name__ == "__main__":
    main()
