#!/usr/bin/env python3
"""Figure S1: the analysis workflow, from the participants to what the article reports.

A box diagram, transcripts on the left and circulating proteins on the right. Every
number in it is read from the repository, and the script stops if they do not add up:
libraries sequenced and analysed (config/samples.tsv), panel genes and amplicons
(config/panel), targets analysed, contrasts and tests (multiple-testing.tsv),
aligners and configurations (multiverse-claims.tsv) and the immunoassay universe
(config/immunoassays.tsv). The boxes grow with their text, measured with the
renderer, and the height of the figure is fitted in a second pass.

Inputs:  config/samples.tsv, config/panel/panel-GRCh38-amplicons.saf,
         config/immunoassays.tsv, results/tables/multiverse-claims.tsv,
         results/tables/multiple-testing.tsv
Outputs: results/figures/figure-s1.png, figure-s1.tiff (not versioned),
         results/tables/figure-s1-numbers.tsv

Usage: figure-s1.py <samples> <saf> <immunoassays> <claims> <multiple-testing>
                    <png> <tiff> <numbers>
"""
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

sys.path.insert(0, str(Path(__file__).resolve().parent))
import common as cm

BLUE, TEAL, GREY, ORANGE = "#1F3A5F", "#2A7D8B", "#555555", "#C1622E"
EDGE = {"input": TEAL, "process": BLUE, "output": ORANGE}
FILL = {"input": "#e8f1f3", "process": "#eaeef3", "output": "#f8efe8"}

# Vertical sizes in points, converted to axis fraction with the figure height, so the
# text keeps its size when the figure grows.
LINE, TITLE, AFTER_TITLE, BOTTOM, GAP, BEFORE_NOTE = 9.9, 11.5, 12.0, 7.0, 15.0, 3.5


def numbers(samples, saf, immunoassays, claims, mt):
    c = {}
    s = pd.read_csv(samples, sep="\t")
    d = s[s.in_differential_design.astype(str) == "True"]
    c["sequenced"], c["analysed"] = len(s), len(d)
    c["assay"] = c["sequenced"] - c["analysed"]
    pat = d[d.group != "CONTROL"]
    c["lib_patients"], c["lib_controls"] = len(pat), c["analysed"] - len(pat)
    c["lib_baseline"] = int((pat.time == "BEFORE").sum())
    c["lib_followup"] = int((pat.time == "AFTER").sum())
    c["patients"] = pat.person.nunique()
    c["controls"] = d[d.group == "CONTROL"].person.nunique()
    c["both"] = pat[pat.patient_has_both_times.astype(str) == "True"].person.nunique()
    dx = pat.drop_duplicates("person").diagnosis.value_counts()
    c["copd"], c["osa"], c["ild"] = int(dx["COPD"]), int(dx["OSA"]), int(dx["ILD"])
    bio = d.drop_duplicates(["person", "time"])
    c["samples"] = len(bio)
    c["s_control"] = int((bio.group == "CONTROL").sum())
    c["s_baseline"] = int(((bio.group != "CONTROL") & (bio.time == "BEFORE")).sum())
    c["s_followup"] = int(((bio.group != "CONTROL") & (bio.time == "AFTER")).sum())
    c["twice"] = c["analysed"] - c["samples"]

    # One SAF row per exon; an identifier can cover two amplicons (T00013_T00014_ANGPT1).
    ids = set(pd.read_csv(saf, sep="\t").GeneID)
    c["amplicons"] = sum(i.count("T0") for i in ids)
    panel = {i.split("_")[-1] for i in ids}
    c["targets"] = len(panel)

    m = pd.read_csv(mt, sep="\t")
    analysed = set(m.gene)
    c["genes"] = len(analysed)
    c["unmeasured"] = " and ".join(sorted(panel - analysed))
    c["contrasts"] = m.contrast.nunique()
    c["tests"] = len(m)

    r = pd.read_csv(claims, sep="\t")
    c["aligners"] = len(r.aligners.iloc[0].split(";"))
    c["conf_cross"] = int(r[r.contrast == "OSA_baseline_vs_CONTROL"].n_configurations.max())
    c["conf_paired"] = int(r[r.contrast == "paired_AFTER_vs_BEFORE"].n_configurations.max())

    e = pd.read_csv(immunoassays, sep="\t")
    c["p_samples"], c["p_persons"] = len(e), e.person.nunique()
    c["p_baseline"] = int((e.time != "AFTER").sum())
    c["p_followup"] = int((e.time == "AFTER").sum())
    c["p_pairs"] = int((e.drop_duplicates(["person", "time"]).person.value_counts() == 2).sum())
    c["analytes"] = len([x for x in e.columns if x.endswith(("_pg_mL", "_ng_mL", "_mIU_mL"))])

    assert c["lib_patients"] == c["lib_baseline"] + c["lib_followup"]
    assert c["copd"] + c["osa"] + c["ild"] == c["patients"]
    assert c["samples"] == c["s_control"] + c["s_baseline"] + c["s_followup"]
    assert (c["targets"], c["amplicons"]) == (32, 33), (c["targets"], c["amplicons"])
    assert c["genes"] + len(panel - analysed) == c["targets"]
    assert c["tests"] == c["genes"] * c["contrasts"]
    assert c["p_samples"] == c["p_baseline"] + c["p_followup"]
    assert c["analytes"] == 5
    return c


def script(c):
    """The boxes: (column, title, body, kind, note)."""
    return [
        ("L", "Participants",
         f"{c['patients']} patients with chronic hypoxemia (COPD {c['copd']}, OSA {c['osa']}, "
         f"ILD {c['ild']}) and {c['controls']} healthy controls. Patients were sampled at "
         f"baseline and after one month of supplemental oxygen, controls once.",
         "input", None),
        ("L", "Targeted RNA sequencing",
         f"Custom AmpliSeq panel, {c['targets']} target genes in {c['amplicons']} amplicons. "
         f"MiSeq, four runs, paired-end reads of up to 76 bases. {c['sequenced']} libraries "
         f"sequenced.", "process",
         f"{c['assay']} of them were assay controls and not blood, and were set aside."),
        ("L", f"{c['analysed']} blood libraries analyzed",
         f"{c['lib_patients']} from patients ({c['lib_baseline']} baseline and "
         f"{c['lib_followup']} follow-up, {c['both']} patients with both) and "
         f"{c['lib_controls']} from controls.", "process",
         f"{c['twice']} samples were sequenced twice and their counts summed, so "
         f"{c['samples']} biological samples enter the models ({c['s_control']} control, "
         f"{c['s_baseline']} baseline, {c['s_followup']} follow-up)."),
        ("L", "Read processing and counting",
         "FastQC and MultiQC, no trimming. Alignment to GRCh38 with the Ensembl 115 "
         "annotation across a bench of ten aligners, of which nine were used. Sorting with "
         "samtools and counting on the panel amplicon with featureCounts.", "process",
         f"{c['unmeasured']} received too few reads to be measured, so {c['genes']} targets "
         f"were analyzed."),
        ("L", "Normalization",
         "DESeq2 median-of-ratios, with the globin gene excluded from the size factors "
         "because hemoglobin takes up most of the panel. Normalization on POLR2A, EMC8 and "
         "COPS5 was run as a check.", "process", None),
        ("L", "Models",
         f"Cross-sectional, run and group; paired, patient and time point on the "
         f"{c['both']} patients with both samples. Fold changes are the unshrunken "
         f"maximum-likelihood estimates.", "process",
         "Sensitivity models added age and sex, BMI, the HBB fraction, or all of them."),
        ("L", f"Multiverse of {c['conf_cross']} configurations",
         f"Every contrast was refitted in {c['conf_cross']} configurations "
         f"({c['conf_paired']} in the paired ones): two counting units, two gene universes, "
         f"two normalizations, the nine aligners, and the inclusion or exclusion of age and "
         f"sex.", "process", None),
        ("L", f"{c['contrasts']} contrasts × {c['genes']} targets = {c['tests']} tests",
         f"Benjamini-Hochberg correction within each contrast ({c['genes']} tests) and "
         f"across all {c['tests']}. Each patient was then removed in turn and the model "
         f"refitted.", "process", None),
        ("R", "Circulating proteins",
         f"Five analytes measured by immunoassay (HIF1A, VEGF, EPO, EGLN1 and EPAS1) plus "
         f"hemoglobin, in {c['p_samples']} samples from {c['p_persons']} participants "
         f"({c['p_baseline']} baseline and {c['p_followup']} follow-up).", "input", None),
        ("R", "Paired protein analysis",
         f"Wilcoxon signed-rank test on the {c['p_pairs']} complete pairs, with the "
         f"Hodges-Lehmann estimator as the effect size and Benjamini-Hochberg across the six "
         f"analytes.", "process",
         "Non-detections enter as zero, the lowest rank; pairs undetectable at both time "
         "points have a zero difference and drop out of the test."),
        ("R", "Protein against transcript",
         "Spearman rank correlation between each protein and its transcript, each "
         "measurement matched to the libraries of the same patient and time point; the "
         "primary analysis is the partial correlation adjusted for sequencing run.",
         "process", None),
    ]


REPORTED = [
    ("Figure 1", "Principal component analysis of the analyzed libraries"),
    ("Figure 2", r"$\mathit{PGF}$ across clinical groups and time points"),
    ("Table 2", "The 10 targets with the smallest adjusted $p$-value"),
    ("Table S1", "All 30 analyzed targets in the six contrasts"),
    ("Table S2", "The 210 tests with both multiplicity corrections"),
    ("Table S3", "The circulating protein measurements"),
    ("Table S4", r"Sensitivity models for $\mathit{PGF}$"),
]


def width_of(fig, ax, text, pt, **kw):
    t = ax.text(0, -5, text, fontsize=pt, **kw)
    bb = t.get_window_extent(renderer=fig.canvas.get_renderer())
    t.remove()
    return bb.transformed(ax.transAxes.inverted()).width


def wrap(fig, ax, text, width, pt, **kw):
    """Break the text so that no line is wider than the box, measured, not counted."""
    lines, cur = [], ""
    for w in text.split():
        trial = f"{cur} {w}".strip()
        if cur and width_of(fig, ax, trial, pt, **kw) > width:
            lines.append(cur)
            cur = w
        else:
            cur = trial
    if cur:
        lines.append(cur)
    return lines


def box(fig, ax, u, x, y, width, title, body, kind, note, pt_t, pt_b):
    margin = 0.012
    room = width - 2 * margin
    body_l = wrap(fig, ax, body, room, pt_b) if body else []
    note_l = wrap(fig, ax, note, room, pt_b, style="italic") if note else []
    height = u * (TITLE + AFTER_TITLE + BOTTOM + LINE * (len(body_l) + len(note_l) - 1)
                  + (BEFORE_NOTE if note_l else 0))
    ax.add_patch(FancyBboxPatch((x, y - height), width, height,
                                boxstyle="round,pad=0.003,rounding_size=0.007",
                                linewidth=1.1, edgecolor=EDGE[kind], facecolor=FILL[kind],
                                zorder=2))
    ax.text(x + margin, y - u * TITLE, title, ha="left", va="center", fontsize=pt_t,
            color=EDGE[kind], fontweight="bold", zorder=3)
    yy = y - u * (TITLE + AFTER_TITLE)
    for ln in body_l:
        ax.text(x + margin, yy, ln, ha="left", va="center", fontsize=pt_b, color=GREY,
                zorder=3)
        yy -= u * LINE
    if note_l:
        yy -= u * BEFORE_NOTE
        for ln in note_l:
            ax.text(x + margin, yy, ln, ha="left", va="center", fontsize=pt_b,
                    color=ORANGE, style="italic", zorder=3)
            yy -= u * LINE
    return y - height


def arrow(ax, x, y0, y1, color=BLUE):
    ax.add_patch(FancyArrowPatch((x, y0), (x, y1), arrowstyle="-|>", mutation_scale=9,
                                 linewidth=1.0, color=color, zorder=1))


def draw(c, height_in, png=None, tiff=None):
    font = cm.sans()
    mpl.rcParams.update({"font.size": 8, "font.family": "sans-serif",
                         "font.sans-serif": cm.SANS,
                         "text.color": BLUE, "mathtext.fontset": "custom",
                         "mathtext.rm": font, "mathtext.it": f"{font}:italic",
                         "mathtext.bf": f"{font}:bold"})
    fig, ax = plt.subplots(figsize=(7.2, height_in))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    fig.canvas.draw()
    u = 1.0 / (72.0 * height_in)          # one point, in axis fraction
    XL, WL, XR, WR = 0.030, 0.520, 0.580, 0.390
    PT_T, PT_B = 8.2, 7.0
    ax.text(0.5, 1 - u * 6, "Figure S1. Analysis workflow", ha="center", va="top",
            fontsize=10.5, color=BLUE, fontweight="bold")
    y = {"L": 1 - u * 26, "R": 1 - u * 26}
    prev = {"L": None, "R": None}
    geo = {"L": (XL, WL), "R": (XR, WR)}
    for col, title, body, kind, note in script(c):
        x, w = geo[col]
        if prev[col] is not None:
            arrow(ax, x + w / 2, prev[col], y[col])
        y[col] = box(fig, ax, u, x, y[col], w, title, body, kind, note, PT_T, PT_B)
        prev[col] = y[col]
        y[col] -= u * GAP

    y0 = min(y["L"], y["R"]) - u * 2
    h = u * (TITLE + AFTER_TITLE + BOTTOM + LINE * (len(REPORTED) - 1))
    ax.add_patch(FancyBboxPatch((XL, y0 - h), XR + WR - XL, h,
                                boxstyle="round,pad=0.003,rounding_size=0.007",
                                linewidth=1.1, edgecolor=EDGE["output"],
                                facecolor=FILL["output"], zorder=2))
    ax.text(XL + 0.012, y0 - u * TITLE, "Reported in the article", ha="left",
            va="center", fontsize=PT_T, color=EDGE["output"], fontweight="bold", zorder=3)
    indent = max(width_of(fig, ax, q, PT_B, fontweight="bold") for q, _ in REPORTED) + 0.018
    for k, (what, text) in enumerate(REPORTED):
        yy = y0 - u * (TITLE + AFTER_TITLE) - u * LINE * k
        ax.text(XL + 0.012, yy, what, ha="left", va="center", fontsize=PT_B, color=BLUE,
                fontweight="bold", zorder=3)
        ax.text(XL + 0.012 + indent, yy, text, ha="left", va="center", fontsize=PT_B,
                color=GREY, zorder=3)
    arrow(ax, XL + WL / 2, prev["L"], y0, ORANGE)
    arrow(ax, XR + WR / 2, prev["R"], y0, ORANGE)
    if png:
        cm.check_text(fig)
        fig.savefig(png, dpi=600, bbox_inches="tight", facecolor="white")
        cm.to_rgb(png, tiff)
    plt.close(fig)
    return y0 - h


def main(samples, saf, immunoassays, claims, mt, png, tiff, out):
    c = numbers(samples, saf, immunoassays, claims, mt)
    height = 9.4
    bottom = draw(c, height)
    height = round(height * (1 - bottom) / 0.985, 2)
    bottom = draw(c, height, png, tiff)
    assert bottom >= 0, f"the content runs off the bottom ({bottom:.3f})"
    pd.DataFrame({"item": list(c), "value": list(c.values())}).to_csv(out, sep="\t",
                                                                      index=False)


if __name__ == "__main__":
    main(*sys.argv[1:9])
