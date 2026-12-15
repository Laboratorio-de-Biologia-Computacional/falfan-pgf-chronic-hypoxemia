#!/usr/bin/env python3
"""Figure 1: principal component analysis of the 92 libraries, STAR, run removed.

The coordinates are those of stage 05 (`pca-components.tsv`, matrix `run_removed`,
aligner STAR); the two panels are the same components coloured by diagnosis and by
time point. The sign of a principal component is arbitrary: each one is oriented
so that the HBB fraction decreases along it, which is the orientation of the
article. The caption figures (variance, and the p-values of run, depth, HBB fraction
and diagnosis on PC1 and PC2) are written to a table, not by hand.

Inputs:  results/tables/pca-components.tsv, pca-variance.tsv, pca-associations.tsv,
         config/samples.tsv
Outputs: results/figures/figure-1.png (600 dpi, 170 mm, 8-bit RGB),
         results/figures/figure-1.tiff (not versioned),
         results/tables/figure-1-caption.tsv

Usage: figure-1.py <components> <variance> <associations> <samples> <png> <tiff> <caption>
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as cm

ALIGNER = "star"
MATRIX = "run_removed"
BY_DX = [("CONTROL", "Control"), ("COPD", "COPD"), ("OSA", "OSA"), ("ILD", "ILD")]
BY_TIME = [("CONTROL", "Control"), ("BEFORE", "Before"), ("AFTER", "After")]


def panel(ax, d, col, labels, title):
    for key, name in labels:
        s = d[d[col] == key]
        ax.scatter(s.PC1, s.PC2, s=13, c=cm.COLOR[key], alpha=0.85, linewidths=0.35,
                   edgecolors="white", label=f"{name} (n={len(s)})", zorder=3)
    ax.set_title(title, loc="left")
    ax.set_xticks([])
    ax.set_yticks([])
    ax.margins(0.08)
    leg = ax.legend(frameon=False, loc="best", handletextpad=0.3, borderpad=0.2,
                    labelspacing=0.25)
    for h in leg.legend_handles:
        h.set_sizes([16])


def main(components, variance, associations, samples, png, tiff, caption):
    c = pd.read_csv(components, sep="\t")
    c = c[(c.matrix == MATRIX) & (c.aligner == ALIGNER)].copy()
    for pc in ("PC1", "PC2"):
        if stats.spearmanr(c[pc], c.hbb_fraction)[0] > 0:
            c[pc] = -c[pc]
    s = cm.design(samples)
    d = c.merge(s[["library", "diagnosis", "time"]], on="library")
    assert len(d) == 92 and d.diagnosis.notna().all(), len(d)

    v = pd.read_csv(variance, sep="\t")
    v = v[(v.matrix == MATRIX) & (v.aligner == ALIGNER)].set_index("pc").variance_pct

    cm.style()
    fig, axes = plt.subplots(1, 2, figsize=(cm.WIDTH, cm.WIDTH * 0.47))
    panel(axes[0], d, "diagnosis", BY_DX, "Diagnostic groups")
    panel(axes[1], d, "time", BY_TIME, "Time on supplemental oxygen")
    for ax in axes:
        ax.set_xlabel(f"PC1 ({v['PC1']:.1f}% of variance)")
    axes[0].set_ylabel(f"PC2 ({v['PC2']:.1f}% of variance)")
    cm.panel_letters(axes, "ab")
    fig.tight_layout()
    cm.save(fig, png, tiff)

    a = pd.read_csv(associations, sep="\t")
    a = a[(a.matrix == MATRIX) & (a.aligner == ALIGNER) & a.pc.isin(["PC1", "PC2"])
          & a.variable.isin(["run", "depth", "hbb_fraction", "diagnosis"])]
    rows = [dict(item="variance_pct", pc=pc, value=round(float(v[pc]), 3))
            for pc in ("PC1", "PC2")]
    rows += [dict(item=f"p_{r.variable}", pc=r.pc, value=r.p) for r in a.itertuples()]
    rows += [dict(item=f"n_{k.lower()}", pc="", value=int((d[col] == k).sum()))
             for col, labels in (("diagnosis", BY_DX), ("time", BY_TIME[1:]))
             for k, _ in labels]
    pd.DataFrame(rows, dtype=object).to_csv(caption, sep="\t", index=False)


if __name__ == "__main__":
    main(*sys.argv[1:8])
