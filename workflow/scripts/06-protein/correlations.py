#!/usr/bin/env python3
"""Protein against transcript: Spearman correlations, adjusted for the sequencing run.

Each immunoassay measurement is matched to the libraries of the same person and time
point in config/samples.tsv (the time is the label of the immunoassay record). The
libraries of one person and time point are summed, as in the differential analysis,
and the summed points are normalized by the DESeq2 median of ratios with every panel
gene except HBB as control genes. The run of a summed point is the run of its deepest
library. The HBB fraction of a point is HBB over all panel counts.

Seven pairs: HIF1A-HIF1A, VEGF-VEGFA, VEGF-VEGFB, EPO-EPO, EGLN1-EGLN1, EPAS1-EPAS1 and
blood hemoglobin against the HBB fraction. For each: the raw Spearman correlation, the
partial rank correlation on the run (the run moves VEGF protein and the transcripts, so
it confounds), and on the run and the HBB fraction; Benjamini-Hochberg across the seven.
Also the correlation within each run, and each variable against the run
(Kruskal-Wallis), in all points, in cases and in controls.

The points of a person sampled twice are not independent, so the p-values are optimistic.

Inputs:  config/immunoassays.tsv, config/samples.tsv,
         results/counts/star/amplicons.tsv (stage 03)
Outputs: results/tables/protein-transcript.tsv, protein-transcript-by-run.tsv,
         protein-run.tsv

Usage: correlations.py <immunoassays.tsv> <samples.tsv> <amplicons.tsv> <out> <by-run> <run>
"""
import sys

import numpy as np
import pandas as pd
from scipy import stats

PAIRS = [("HIF1A_pg_mL", "HIF1A"), ("VEGF_pg_mL", "VEGFA"), ("VEGF_pg_mL", "VEGFB"),
         ("EPO_mIU_mL", "EPO"), ("EGLN1_ng_mL", "EGLN1"), ("EPAS1_pg_mL", "EPAS1"),
         ("hemoglobin_g_dL", "HBB_fraction")]


def bh(p):
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    q[ok] = stats.false_discovery_control(p[ok], method="bh")
    return q


def size_factors(c):
    """DESeq2 median of ratios, every gene except HBB as control, genes with no zero."""
    ctl = c.drop(index="HBB")
    lg = np.log(ctl[(ctl > 0).all(axis=1)])
    return np.exp(lg.sub(lg.mean(axis=1), axis=0).median(axis=0))


def partial(x, y, Z):
    """Partial Spearman: Pearson correlation of the residuals of the ranks of x and y
    on the columns of Z (with intercept); n - 2 - columns of Z degrees of freedom."""
    Z = np.column_stack([np.ones(len(x)), Z])
    rx, ry = stats.rankdata(x), stats.rankdata(y)
    ex = rx - Z @ np.linalg.lstsq(Z, rx, rcond=None)[0]
    ey = ry - Z @ np.linalg.lstsq(Z, ry, rcond=None)[0]
    r = float(np.corrcoef(ex, ey)[0, 1])
    df = len(x) - 2 - (Z.shape[1] - 1)
    return r, float(2 * stats.t.sf(abs(r) * np.sqrt(df / (1 - r ** 2)), df))


def main(src, samples, amplicons, out, out_run, out_kw):
    e = pd.read_csv(src, sep="\t")
    s = pd.read_csv(samples, sep="\t")
    s = s[s.in_differential_design.astype(str) == "True"].copy()
    s["point"] = s.person + "|" + s.time

    a = pd.read_csv(amplicons, sep="\t").drop(columns="length").set_index("amplicon")
    a.index = a.index.str.replace(r"^T[0-9]+_(T[0-9]+_)?", "", regex=True)
    c = a.groupby(level=0).sum()[s.library]
    cp = c.T.groupby(s.set_index("library").point).sum().T
    norm = cp / size_factors(cp)
    hbb = cp.loc["HBB"] / cp.sum()
    depth = c.sum()
    run = {p: s.set_index("library").run[max(g.library, key=lambda m: depth[m])]
           for p, g in s.groupby("point")}

    point = (e.person + "|" + e.time).where(lambda p: p.isin(cp.columns))
    runs = point.map(run)
    print(f"{point.notna().sum()} of {len(e)} measurements matched to a sequenced point")

    def transcript(gene):
        return point.map(hbb if gene == "HBB_fraction" else norm.loc[gene])

    rows = []
    for prot, gene in PAIRS:
        x, t = e[prot], transcript(gene)
        m = x.notna() & t.notna()
        r, p = stats.spearmanr(x[m], t[m])
        Zr = pd.get_dummies(runs[m].astype(int).astype(str), drop_first=True).astype(float).to_numpy()
        rr, pr = partial(x[m], t[m], Zr)
        row = dict(protein=prot, transcript=gene, n=int(m.sum()), rho=round(float(r), 3), p=p,
                   rho_run=round(rr, 3), p_run=pr)
        if gene != "HBB_fraction":
            rg, pg = partial(x[m], t[m], np.column_stack([Zr, stats.rankdata(point[m].map(hbb))]))
            row.update(rho_run_hbb=round(rg, 3), p_run_hbb=pg)
        rows.append(row)
    T = pd.DataFrame(rows)
    T["padj_BH"] = bh(T.p)
    T["padj_BH_run"] = bh(T.p_run)
    T.to_csv(out, sep="\t", index=False)

    rows = []
    for prot, gene in PAIRS:
        x, t = e[prot], transcript(gene)
        for k in sorted(runs.dropna().unique()):
            m = (runs == k) & x.notna() & t.notna()
            r, p = stats.spearmanr(x[m], t[m]) if x[m].nunique() > 1 else (np.nan, np.nan)
            rows.append(dict(protein=prot, transcript=gene, run=int(k), n=int(m.sum()),
                             rho=round(float(r), 3), p=p))
    pd.DataFrame(rows).to_csv(out_run, sep="\t", index=False)

    control = e.group == "Control"
    variables = {gene: transcript(gene) for _, gene in PAIRS}
    variables.update({prot: e[prot] for prot, _ in PAIRS})
    rows = []
    for name, x in variables.items():
        for subset, mask in (("all", point.notna()), ("cases", point.notna() & ~control),
                             ("controls", point.notna() & control)):
            g = [x[mask & (runs == k)].dropna() for k in sorted(runs.dropna().unique())]
            g = [v for v in g if len(v)]
            p = stats.kruskal(*g).pvalue if sum(v.nunique() for v in g) > len(g) else np.nan
            rows.append(dict(variable=name, points=subset, n=int(sum(len(v) for v in g)), p=p))
    pd.DataFrame(rows).to_csv(out_kw, sep="\t", index=False)
    print(T.to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:])
