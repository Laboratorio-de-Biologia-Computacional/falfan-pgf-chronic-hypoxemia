#!/usr/bin/env python3
"""Figure 2: PGF normalized count by diagnosis at baseline, by time point, and patient
by patient.

Each point is one biological sample (person and time point); a sample sequenced twice
is drawn as the mean of its two normalized libraries (common.gene_by_sample). The
normalization is that of the model: STAR counts per amplicon, DESeq2 median of ratios
with HBB left out of the size factors. The brackets carry the adjusted p-value of the
main configuration from stage 05 (multiverse-claims.tsv), not a test on the plotted
values. The y axis is symmetric-log, linear below 2, so a sample with no PGF read is
drawn at zero instead of being dropped.

Inputs:  results/counts/star/amplicons.tsv, config/samples.tsv,
         results/tables/multiverse-claims.tsv
Outputs: results/figures/figure-2.png, figure-2.tiff (not versioned),
         results/tables/figure-2-data.tsv (the plotted values)

Usage: figure-2.py <amplicons> <samples> <claims> <png> <tiff> <data>
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.lines import Line2D

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as cm

GENE = "PGF"
TICKS = [0, 1, 10, 100]


def box(ax, d, col, order, labels):
    """Box with every point on top: with 3 to 31 samples per group the box alone hides
    how many observations hold it."""
    for i, k in enumerate(order):
        s = d[d[col] == k]["count"].values
        bp = ax.boxplot([s], positions=[i], widths=0.52, showfliers=False,
                        patch_artist=True, zorder=2)
        for b in bp["boxes"]:
            b.set(facecolor="white", edgecolor=cm.COLOR[k], linewidth=0.9)
        for part in ("whiskers", "caps", "medians"):
            for e in bp[part]:
                e.set(color=cm.COLOR[k], linewidth=0.9)
        x = i + np.random.default_rng(0).uniform(-0.17, 0.17, len(s))
        ax.scatter(x, s, s=9, c=cm.COLOR[k], alpha=0.85, linewidths=0.3,
                   edgecolors="white", zorder=3)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels([f"{e}\n(n={int((d[col] == k).sum())})"
                        for k, e in zip(order, labels)])
    ax.set_yscale("symlog", linthresh=2, linscale=0.35)


def bracket(ax, i, j, text, top=0.93):
    """In axis fraction, because the axis is symmetric-log."""
    tr = ax.get_xaxis_transform()
    ax.plot([i, i, j, j], [top - 0.03, top, top, top - 0.03], transform=tr, lw=0.8,
            c="#444444", zorder=4, clip_on=False)
    ax.text((i + j) / 2, top + 0.012, text, transform=tr, ha="center", va="bottom",
            fontsize=7)


def main(amplicons, samples, claims, png, tiff, data):
    d = cm.gene_by_sample(amplicons, samples, GENE)
    assert len(d) == 88, f"{len(d)} biological samples, expected 88"
    rp = cm.claims(claims, GENE)

    cm.style(tick=7)
    fig, axes = plt.subplots(1, 3, figsize=(cm.WIDTH, cm.WIDTH * 0.40))

    baseline = d[d.time.isin(["CONTROL", "BEFORE"])]
    box(axes[0], baseline, "diagnosis", ["CONTROL", "COPD", "OSA", "ILD"],
        ["Control", "COPD", "OSA", "ILD"])
    bracket(axes[0], 0, 2,
            f"adj. p = {rp.loc['OSA_baseline_vs_CONTROL'].padj_main:.3f}")
    axes[0].set_title("At baseline, by diagnosis", loc="left")
    axes[0].set_ylabel(f"{GENE} normalized count")

    box(axes[1], d, "time", ["CONTROL", "BEFORE", "AFTER"],
        ["Control", "Before", "After"])
    bracket(axes[1], 0, 2, f"adj. p = {rp.loc['AFTER_vs_CONTROL'].padj_main:.3f}")
    axes[1].set_title("By time point", loc="left")
    n_b = int(d.time.isin(["CONTROL", "AFTER"]).sum())
    assert n_b == int(rp.loc["AFTER_vs_CONTROL"].n_samples), n_b

    pairs = d[d.time.isin(["BEFORE", "AFTER"])]
    wide = pairs.pivot(index="person", columns="time", values="count").dropna()
    dx = pairs.groupby("person").diagnosis.first()
    for person, f in wide.iterrows():
        axes[2].plot([0, 1], [f.BEFORE, f.AFTER], lw=0.8, c=cm.COLOR[dx[person]],
                     alpha=0.75, zorder=2, marker="o", ms=2.6, mec="white", mew=0.3)
    med = wide.median()
    axes[2].plot([0, 1], [med.BEFORE, med.AFTER], lw=1.8, c="black", marker="D",
                 ms=4.5, zorder=5)
    handles = [Line2D([], [], c=cm.COLOR[k], lw=1.2,
                      label=f"{k} ({int((dx[wide.index] == k).sum())})")
               for k in ("COPD", "OSA", "ILD") if (dx[wide.index] == k).any()]
    handles.append(Line2D([], [], c="black", lw=1.8, marker="D", ms=4, label="Median"))
    axes[2].legend(handles=handles, loc="lower center", ncol=2, frameon=False,
                   fontsize=6, handlelength=1.4, columnspacing=0.8,
                   bbox_to_anchor=(0.5, -0.02))
    axes[2].set_xlim(-0.35, 1.35)
    axes[2].set_xticks([0, 1])
    axes[2].set_xticklabels(["Before", "After"])
    axes[2].set_yscale("symlog", linthresh=2, linscale=0.35)
    paired = rp.loc["paired_AFTER_vs_BEFORE"]
    assert len(wide) == int(paired.n_patients), len(wide)
    bracket(axes[2], 0, 1, f"adj. p = {paired.padj_main:.3f}")
    axes[2].set_title(f"Patient by patient (n={len(wide)})", loc="left")

    # One y axis for the three panels, raised until the highest point stays below the
    # bracket (0.86 of the axis).
    lo = min(a.get_ylim()[0] for a in axes)
    hi = max(a.get_ylim()[1] for a in axes)
    top = float(d["count"].max())
    for _ in range(40):
        axes[0].set_ylim(lo, hi)
        y = axes[0].transAxes.inverted().transform(
            axes[0].transData.transform((0, top)))[1]
        if y <= 0.86:
            break
        hi *= 1.15
    for k, ax in enumerate(axes):
        ax.set_ylim(lo, hi)
        ax.set_yticks(TICKS)
        ax.get_yaxis().set_major_formatter(
            mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        if k:
            ax.set_yticklabels([])
    cm.panel_letters(axes, "abc")
    fig.tight_layout()
    cm.save(fig, png, tiff)

    out = d[["person", "time", "diagnosis", "count"]].copy()
    out["count"] = out["count"].round(4)
    out.sort_values(["time", "diagnosis", "person"]).to_csv(data, sep="\t", index=False)


if __name__ == "__main__":
    main(*sys.argv[1:7])
