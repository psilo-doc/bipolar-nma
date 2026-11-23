#!/usr/bin/env python3

import os
RESEARCH_DIR = os.environ.get("RESEARCH_DIR", "<RESEARCH_DIR>")  # parent folder of the project tree; set before running
import pandas as pd
import subprocess
import sys

# ───────────── CONFIG ─────────────
file_path = (
    RESEARCH_DIR + "/"
    "bipolar_network_meta_analysis/00_raw_data/literature/"
    "coordinate_studies/coordinates.csv"
)

output_dir = (
    RESEARCH_DIR + "/"
    "bipolar_network_meta_analysis/02_peak_outputs/coordinate_studies"
)
final_data_dir = (
    RESEARCH_DIR + "/"
    "bipolar_network_meta_analysis/02_peak_outputs/coordinate_studies"
)
mni_template = "/usr/local/fsl/data/standard/MNI152_T1_2mm.nii.gz"
# ────────────────────────────────────
os.environ["DYLD_LIBRARY_PATH"] = "/opt/homebrew/opt/gcc/lib/gcc/current"
# Ensure output dirs exist
os.makedirs(final_data_dir, exist_ok=True)
os.makedirs(output_dir, exist_ok=True)

# Initialize FSL environment
os.environ["FSLDIR"] = "/usr/local/fsl"
os.environ["PATH"] += os.pathsep + os.path.join(os.environ["FSLDIR"], "bin")
subprocess.run("bash -lc 'source $FSLDIR/etc/fslconf/fsl.sh'", shell=True)

# ─── Load and filter data ───
df = pd.read_csv(file_path)
df.columns = (
    df.columns
      .str.strip()
      .str.lower()
      .str.replace(r"\s+", "_", regex=True)
)

print(f"✅ Loaded {len(df)} coordinates from {len(df['study_id'].unique())} studies\n")

# ─── Generate masks ───
for study in df["study_id"].str.strip().unique():
    coords = df[df["study_id"].str.strip() == study]
    study_out = os.path.join(output_dir, study)
    os.makedirs(study_out, exist_ok=True)
    study_prefix = os.path.join(study_out, "all_peaks")

    print(f"🔄 Processing {study} ({len(coords)} peaks)…")

    # Blank mask
    subprocess.run(
        f"fslmaths {mni_template} -mul 0 {study_prefix} -odt float",
        shell=True,
    )

    for j, (_, row) in enumerate(coords.iterrows()):
        x, y, z = row["mnix"], row["mniy"], row["mniz"]

        proc = subprocess.run(
            ["std2imgcoord", "-img", mni_template, "-std", mni_template, "-vox"],
            input=f"{x} {y} {z}\n",
            capture_output=True,
            text=True,
        )
        if proc.returncode:
            print(f" ⚠️ std2imgcoord failed for ({x},{y},{z})")
            continue

        try:
            xv, yv, zv = map(lambda v: round(float(v)), proc.stdout.split())
        except Exception:
            print(f" ❌ Could not parse voxel coords: {proc.stdout.strip()}")
            continue

        peak_nii = os.path.join(study_out, f"{study}_peak_{j}.nii.gz")
        sph_nii  = os.path.join(study_out, f"{study}_peak_{j}_sphere.nii.gz")
        bin_nii  = os.path.join(study_out, f"{study}_peak_{j}_sphere_bin.nii.gz")

        subprocess.run(
            f"fslmaths {mni_template} -mul 0 -add 1 "
            f"-roi {xv} 1 {yv} 1 {zv} 1 0 1 {peak_nii} -odt float",
            shell=True,
        )
        subprocess.run(
            f"fslmaths {peak_nii} -kernel sphere 4 -dilD {sph_nii} -odt float",
            shell=True,
        )
        subprocess.run(
            f"fslmaths {sph_nii} -bin {bin_nii}",
            shell=True,
        )
        subprocess.run(
            f"fslmaths {study_prefix} -add {bin_nii} {study_prefix}",
            shell=True,
        )

    # Final binarized mask
    subprocess.run(
        f"fslmaths {study_prefix} -bin {study_prefix}",
        shell=True,
    )

    # Copy consistent geometry to suppress FSLeyes warnings
    subprocess.run(
        f"fslcpgeom {mni_template} {study_prefix}",
        shell=True,
    )

    print(f"   ✔️  Combined mask at: {study_prefix}.nii.gz\n")

print("🎉 All done! Check your outputs in:\n   " + output_dir)
