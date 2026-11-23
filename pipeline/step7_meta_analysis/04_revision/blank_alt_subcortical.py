#!/usr/bin/env python3
"""The 4-mm and full-parcel sensitivity runs (R1-M2) kept only the mri_segstats text outputs, not the group Z-maps, so their
12 subcortical columns cannot be re-extracted with the Harvard-Oxford atlas and are set to NaN here. The alternative-radius
comparison is therefore restricted to the 7 cortical networks (the only values quoted). Usage: blank_alt_subcortical.py <in.csv> <out.csv>"""
import sys, pandas as pd, numpy as np
SUB=["L_Thalamus","L_Caudate","L_Putamen","L_Pallidum","L_Hippocampus","L_Amygdala","R_Thalamus","R_Caudate","R_Putamen","R_Pallidum","R_Hippocampus","R_Amygdala"]
d=pd.read_csv(sys.argv[1]); d[SUB]=np.nan; d.to_csv(sys.argv[2],index=False); print(f"[OK] {sys.argv[2]}: subcortical columns set to NaN for {len(d)} studies")
