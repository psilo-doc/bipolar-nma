#!/usr/bin/env python3
"""
Participant-level quality control of the normative connectome (plot; not included in the published supplement).
Each point is one of the 428 HCP participants: the median, over 197 seed sets, of the participant's whole-brain mean |Z|
relative to the across-participant median for that seed set (log scale). The four excluded participants are labelled.
Usage: python3 make_figureS3_participant_qc.py --qc null_check/qc/participant_qc_summary.csv --out supplement_rev1/FigureS3_participant_QC.png
"""
import argparse
from pathlib import Path
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


def main(a):
    q = pd.read_csv(a.qc).sort_values("median_ratio_across_studies", ascending=False).reset_index(drop=True)
    q["participant"] = q["participant"].astype(str)
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10})
    fig, ax = plt.subplots(figsize=(7.2, 4.2), dpi=300)
    x = np.arange(len(q)) + 1; y = q.median_ratio_across_studies.to_numpy(); ex = q.excluded.astype(bool).to_numpy()
    ax.scatter(x[~ex], y[~ex], s=12, color="#4C72B0", label=f"Retained (N = {(~ex).sum()})")
    ax.scatter(x[ex], y[ex], s=40, color="#C44E52", zorder=5, label=f"Excluded (N = {ex.sum()})")
    for xi, yi, pid in zip(x[ex], y[ex], q.participant[ex]):
        ax.annotate(f"{pid}\n({yi:.1f})", (xi, yi), xytext=(10, 0), textcoords="offset points", fontsize=8, va="center")
    nxt = y[~ex].max(); ax.axhline(nxt, color="#444444", lw=0.8, ls="--")
    ax.text(len(q) * 0.98, nxt * 1.08, f"highest retained participant = {nxt:.2f}", ha="right", fontsize=8, color="#444444")
    ax.axhline(1, color="black", lw=0.6)
    ax.set_yscale("log"); ax.set_xlabel("Participant (ranked)"); ax.set_ylabel("Mean |Z| relative to across-participant median\n(median over 197 seed sets; log scale)")
    ax.legend(frameon=False, fontsize=9, loc="upper right"); ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); out = Path(a.out); out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, dpi=300, facecolor="white"); fig.savefig(out.with_suffix(".pdf"), facecolor="white"); print("wrote", out)
    print(q.head(8).to_string(index=False))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--qc", required=True); ap.add_argument("--out", required=True); main(ap.parse_args())
