"""Shared pieces of the figures of the article: colours, the format checks of Cells,
the conversion to 8-bit RGB, and the normalized counts of a gene.

Cells asks for figures of at least 600 dpi in PNG, JPEG or TIFF, RGB with 8 bits per
channel, all panels in one image, a hyphen and not a dash, a decimal point, and a
thousands comma from five digits on. `check_text` and `to_rgb` enforce that.
"""
import re

import matplotlib as mpl
import matplotlib.font_manager
import numpy as np
import pandas as pd

MM = 1 / 25.4
WIDTH = 170 * MM          # page width of MDPI

# Blue for the controls, warm colours for the patients (Okabe-Ito, readable with
# colour blindness); before and after are two steps of one warm hue.
COLOR = {"CONTROL": "#0072B2", "COPD": "#CC79A7", "OSA": "#E69F00", "ILD": "#D55E00",
         "BEFORE": "#EDB071", "AFTER": "#A64B00"}

AMPLICON_PREFIX = r"^T[0-9]+_(T[0-9]+_)?"


# Cells recommends Arial or Helvetica. Liberation Sans has the metrics of Arial, so
# where Arial is not installed (the compute server) the text takes the same room.
SANS = ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"]


def sans():
    """The first of SANS that is installed."""
    have = {f.name for f in mpl.font_manager.fontManager.ttflist}
    return next(f for f in SANS if f in have or f == "DejaVu Sans")


def style(tick=6):
    mpl.rcParams.update({"font.family": "sans-serif",
                         "font.sans-serif": SANS,
                         "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8,
                         "legend.fontsize": 7, "xtick.labelsize": tick,
                         "ytick.labelsize": 6, "axes.spines.top": False,
                         "axes.spines.right": False})


def panel_letters(axes, letters="abc"):
    for ax, letter in zip(axes, letters):
        ax.text(-0.02, 1.06, f"({letter})", transform=ax.transAxes, fontsize=10,
                fontweight="bold", va="bottom", ha="right")


def check_text(fig):
    """No dash, no decimal comma, no number of five digits without a thousands comma."""
    bad = []
    for t in fig.findobj(mpl.text.Text):
        s = t.get_text()
        if "—" in s or "–" in s:
            bad.append(("dash", s))
        if re.search(r"\d,\d", s):
            bad.append(("decimal comma", s))
        if re.search(r"(?<![\d,])\d{5,}", s):
            bad.append(("no thousands comma", s))
    assert not bad, f"text that Cells does not accept in a figure: {bad}"


def to_rgb(png, tiff=None):
    """8-bit RGB without alpha, flattened on white, at 600 dpi; optional TIFF copy."""
    from PIL import Image

    im = Image.open(png).convert("RGBA")
    flat = Image.new("RGB", im.size, (255, 255, 255))
    flat.paste(im, mask=im.split()[-1])
    flat.save(png, dpi=(600, 600))
    if tiff:
        flat.save(tiff, compression="tiff_lzw", dpi=(600, 600))


def save(fig, png, tiff=None):
    check_text(fig)
    fig.savefig(png, dpi=600, bbox_inches="tight")
    to_rgb(png, tiff)


def design(samples):
    """The 92 libraries of the differential design, with their point (person and time)."""
    s = pd.read_csv(samples, sep="\t")
    s = s[s.in_differential_design.astype(str) == "True"].copy()
    s["point"] = s.person + "|" + s.time
    return s


def normalized(amplicons, s):
    """Counts per amplicon divided by the DESeq2 median-of-ratios size factor of each
    library, with every amplicon except those of HBB as control genes; amplicons with
    no read in any library are left out. Rows are named by gene."""
    a = pd.read_csv(amplicons, sep="\t").drop(columns="length").set_index("amplicon")
    a = a[s.library]
    a = a[a.sum(axis=1) > 0]
    a.index = a.index.str.replace(AMPLICON_PREFIX, "", regex=True)
    ctl = a[a.index != "HBB"]
    lg = np.log(ctl[(ctl > 0).all(axis=1)])
    sf = np.exp(lg.sub(lg.mean(axis=1), axis=0).median(axis=0))
    return a / sf


def gene_by_sample(amplicons, samples, gene):
    """One value per biological sample (person and time point): the normalized count
    of the gene, averaged over the libraries of a sample sequenced twice. The model
    sums the raw counts of those libraries and its size factor absorbs the extra
    depth, so the normalized value of the sum is close to the mean of the two."""
    s = design(samples)
    n = normalized(amplicons, s)
    assert (n.index == gene).sum() == 1, f"{gene} is not one amplicon"
    v = n.loc[gene]
    d = s.set_index("library")[["person", "time", "diagnosis", "point"]].assign(count=v)
    libraries = d.groupby("point").size()
    d = d.groupby("point", as_index=False).agg(person=("person", "first"),
                                               time=("time", "first"),
                                               diagnosis=("diagnosis", "first"),
                                               count=("count", "mean"))
    d.attrs["sequenced_twice"] = int((libraries > 1).sum())
    return d


def claims(path, gene):
    c = pd.read_csv(path, sep="\t")
    return c[c.gene == gene].set_index("contrast")
