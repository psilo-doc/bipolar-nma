#!/usr/bin/env python3
"""
Report significant clusters from ALE cluster-level FWE maps.
"""
import argparse
from pathlib import Path
import pandas as pd
import nibabel as nib
import numpy as np
from scipy import ndimage

def get_clusters(img_path, threshold=0.05):
    """Extract clusters from a statistical map."""
    img = nib.load(str(img_path))
    data = np.asanyarray(img.get_fdata())
    affine = img.affine
    
    # Binary mask of significant voxels
    sig_mask = data > 0
    
    # Label connected components
    labeled, n_clusters = ndimage.label(sig_mask)
    
    clusters = []
    for i in range(1, n_clusters + 1):
        cluster_mask = labeled == i
        cluster_size = int(cluster_mask.sum())
        
        # Get peak coordinates
        cluster_vals = data[cluster_mask]
        peak_idx = np.argmax(cluster_vals)
        peak_val = float(cluster_vals[peak_idx])
        
        # Get voxel indices of peak
        indices = np.where(cluster_mask)
        peak_voxel = np.array([indices[0][peak_idx], 
                               indices[1][peak_idx], 
                               indices[2][peak_idx]])
        
        # Convert to MNI coordinates
        peak_mni = nib.affines.apply_affine(affine, peak_voxel)
        
        clusters.append({
            'cluster_id': i,
            'size_voxels': cluster_size,
            'peak_z': peak_val,
            'peak_x': float(peak_mni[0]),
            'peak_y': float(peak_mni[1]),
            'peak_z_coord': float(peak_mni[2])
        })
    
    return pd.DataFrame(clusters).sort_values('peak_z', ascending=False)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--zmap', required=True, help='Path to cluster-level FWE z-map')
    ap.add_argument('--out', help='Output CSV path (optional)')
    ap.add_argument('--min-size', type=int, default=10, 
                   help='Minimum cluster size in voxels')
    args = ap.parse_args()
    
    zmap_path = Path(args.zmap)
    if not zmap_path.exists():
        raise FileNotFoundError(f"Z-map not found: {zmap_path}")
    
    print(f"Extracting clusters from: {zmap_path}")
    clusters_df = get_clusters(zmap_path)
    
    # Filter by size
    clusters_df = clusters_df[clusters_df['size_voxels'] >= args.min_size]
    
    print(f"\nFound {len(clusters_df)} clusters (min size = {args.min_size} voxels)")
    print("\nCluster Summary:")
    print(clusters_df.to_string(index=False))
    
    if args.out:
        out_path = Path(args.out)
        clusters_df.to_csv(out_path, index=False)
        print(f"\nSaved to: {out_path}")

if __name__ == '__main__':
    main()
