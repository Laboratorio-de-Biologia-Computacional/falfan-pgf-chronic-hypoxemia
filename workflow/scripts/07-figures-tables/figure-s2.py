#!/usr/bin/env python3
"""Figure S2: PGF before and after supplemental oxygen, by diagnosis, in the patients
with both samples.

The paired panel of Figure 2 opened by diagnosis. Each line is one patient, coloured
when the normalized count rises and grey when it falls; the values are those of
Figure 2 (common.gene_by_sample). Each panel carries the adjusted p-value of the paired
contrast of that diagnosis in the main configuration (multiverse-claims.tsv) and the
smallest fold change it could have detected with 80% power at a two-sided 5%,
2^((z 0.975 + z 0.80) x SE), with SE the median standard error of the log2 fold change
across the nine aligners in the main configuration of the multiverse grid. With two
ILD patients nothing below about 23-fold was detectable, so that panel bounds nothing.

Inputs:  results/counts/star/amplicons.tsv, config/samples.tsv,
         results/tables/multiverse-claims.tsv,
         results/differential/multiverse-grid.csv.gz (stage 05, not versioned)
Outputs: results/figures/figure-s2.png, figure-s2.tiff (not versioned),
         results/tables/figure-s2-data.tsv (one row per diagnosis)

Usage: figure-s2.py <amplicons> <samples> <claims> <grid> <png> <tiff> <data>
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as cm

GENE = "PGF"
DX = ["COPD", "OSA", "ILD"]
Z = stats.norm.ppf(0.975) + stats.norm.ppf(0.80)
MAIN = dict(unit="panel_amplicon", universe="wide_any_read",
            normalization="panel_without_HBB")


def detectable(grid, claims):
    """Median SE across aligners of the main configuration, for each paired contrast."""
    g = pd.read_csv(grid, usecols=["gene", "contrast", "unit", "universe",
                                   "normalization", "demographics",
                                   "sample_convention", "aligner", "lfcSE"])
    g = g[(g.gene == GENE) & g.contrast.isin([f"paired_{d}" for d in DX])
          & ~g.demographics.astype(bool)]
    for k, v in MAIN.items():
        g = g[g[k] == v]
    out = {}
    for c, s in g.groupby("contrast"):
        s = s[s.sample_convention == claims.loc[c].main_convention]
        assert sorted(s.aligner) == sorted(claims.loc[c].aligners.split(";")), c
        out[c] = 2 ** (Z * s.lfcSE.median())
    return out


def main(amplicons, samples, claims, grid, png, tiff, data):
    d = cm.gene_by_sample(amplicons, samples, GENE)
    rp = cm.claims(claims, GENE)
    det = detectable(grid, rp)

    cm.style(tick=7)
    fig, axes = plt.subplots(1, 3, figsize=(cm.WIDTH, cm.WIDTH * 0.42))
    rows = []
    for ax, dx in zip(axes, DX):
        s = d[(d.diagnosis == dx) & d.time.isin(["BEFORE", "AFTER"])]
        w = s.pivot(index="person", columns="time", values="count").dropna()
        c = f"paired_{dx}"
        est = rp.loc[c]
        assert len(w) == int(est.n_patients), (dx, len(w), est.n_patients)
        for _, f in w.iterrows():
            up = f.AFTER > f.BEFORE
            ax.plot([0, 1], [f.BEFORE, f.AFTER], lw=0.8,
                    c=cm.COLOR["AFTER"] if up else "#BBBBBB",
                    alpha=0.85 if up else 0.7, zorder=2)
        ax.scatter([0] * len(w), w.BEFORE, s=11, c=cm.COLOR["BEFORE"],
                   linewidths=0.3, edgecolors="white", zorder=3)
        ax.scatter([1] * len(w), w.AFTER, s=11, c=cm.COLOR["AFTER"],
                   linewidths=0.3, edgecolors="white", zorder=3)
        ax.set_xlim(-0.35, 1.35)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["Before", "After"])
        ax.set_yscale("symlog", linthresh=2, linscale=0.35)
        tr = ax.get_xaxis_transform()
        ax.plot([0, 0, 1, 1], [0.90, 0.93, 0.93, 0.90], transform=tr, lw=0.8,
                c="#444444", zorder=4, clip_on=False)
        ax.text(0.5, 0.945, f"adj. p = {est.padj_main:.2f}", transform=tr,
                ha="center", va="bottom", fontsize=7)
        ax.text(0.5, 0.045, f"detectable from {det[c]:.1f}×",
                transform=ax.transAxes, ha="center", va="bottom", fontsize=7,
                color="#555555")
        ax.set_title(f"{dx} (n={len(w)} patients)", loc="left")
        rows.append(dict(diagnosis=dx, contrast=c, patients=len(w),
                         samples=int(est.n_samples),
                         rises=int((w.AFTER > w.BEFORE).sum()),
                         log2fc=round(float(est.log2fc_main), 4),
                         padj=round(float(est.padj_main), 4),
                         min_detectable_fold=round(float(det[c]), 2),
                         model=est.models_used))

    axes[0].set_ylabel(f"{GENE} normalized count")
    lo = min(a.get_ylim()[0] for a in axes)
    hi = max(a.get_ylim()[1] for a in axes)
    for k, ax in enumerate(axes):
        ax.set_ylim(lo, hi)
        ax.set_yticks([0, 1, 10, 100])
        ax.get_yaxis().set_major_formatter(
            mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        if k:
            ax.set_yticklabels([])
    cm.panel_letters(axes, "abc")
    fig.tight_layout()
    cm.save(fig, png, tiff)
    pd.DataFrame(rows).to_csv(data, sep="\t", index=False)


if __name__ == "__main__":
    main(*sys.argv[1:8])
