#!/usr/bin/env python3
"""Circulating proteins before and after oxygen: detection, paired test and its sensitivity.

Five analytes by immunoassay (HIF1A, VEGF, EPO, EGLN1, EPAS1) and hemoglobin, 86
measurements of 61 participants (Table S3). The paired test uses the participants
measured at both time points (25 pairs), with the time label of the immunoassay record.

- A value of 0 is a non-detection (left-censored), so the logarithm is not available and
  the test is the Wilcoxon signed-rank test on the paired differences, with the
  Hodges-Lehmann estimator and its distribution-free 95% interval as the effect size.
  Zero differences are dropped (Wilcoxon's method). With zero or tied differences the
  exact distribution does not apply, so the p-value uses the normal approximation with
  the tie correction and no continuity correction; scipy >= 1.13 would otherwise use the
  exact distribution under ties.
- The six analytes are corrected with Benjamini-Hochberg.
- A pair with a non-detection at only one time point has a difference that depends on
  the value given to the non-detection, so the test is repeated with 0, half and 0.99
  times the lowest detected concentration of each analyte.
- Two measurements of the same person and time point are averaged into one.

Input:   config/immunoassays.tsv
Outputs: results/tables/protein-detection.tsv, protein-paired.tsv, protein-paired-substitution.tsv

Usage: paired.py <immunoassays.tsv> <detection.tsv> <paired.tsv> <substitution.tsv>
"""
import sys

import numpy as np
import pandas as pd
from scipy import stats

ANALYTES = ["HIF1A_pg_mL", "VEGF_pg_mL", "EPO_mIU_mL", "EGLN1_ng_mL", "EPAS1_pg_mL",
            "hemoglobin_g_dL"]


def bh(p):
    """Benjamini-Hochberg; NaN stay NaN."""
    p = np.asarray(p, float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if ok.any():
        q[ok] = stats.false_discovery_control(p[ok], method="bh")
    return q


def wilcoxon(d):
    """Signed-rank test on the differences d without the zeros: exact if there are no
    zeros and no ties among |d|, otherwise normal approximation with tie correction."""
    d = np.asarray(d, float)
    nz = d[d != 0]
    if len(nz) == 0:
        return np.nan, 1.0
    approx = len(nz) < len(d) or len(np.unique(np.abs(nz))) < len(nz)
    r = stats.wilcoxon(nz, zero_method="wilcox", alternative="two-sided",
                       method="approx" if approx else "exact")
    return float(r.statistic), float(r.pvalue)


def hodges_lehmann(d, alpha=0.05):
    """Median of the Walsh averages and its distribution-free interval."""
    d = np.asarray(d, float)
    n = len(d)
    walsh = np.sort([(d[i] + d[j]) / 2 for i in range(n) for j in range(i, n)])
    z = stats.norm.ppf(1 - alpha / 2)
    k = int(np.floor(n * (n + 1) / 4 - z * np.sqrt(n * (n + 1) * (2 * n + 1) / 24)))
    return float(np.median(walsh)), float(walsh[k]), float(walsh[len(walsh) - 1 - k])


def pairs(e, analyte):
    """Before and after of the participants measured at both time points."""
    w = e[e.time != "CONTROL"].pivot_table(index="person", columns="time", values=analyte,
                                           aggfunc="mean").dropna()
    return w["BEFORE"].to_numpy(float), w["AFTER"].to_numpy(float)


def main(src, out_detection, out_paired, out_substitution):
    e = pd.read_csv(src, sep="\t")

    det = pd.DataFrame([dict(
        analyte=a, measurements=int(e[a].notna().sum()), non_detections=int((e[a] == 0).sum()),
        pct_non_detected=round(100 * float((e[a] == 0).mean()), 1),
        median=round(float(e[a].median()), 3), q25=round(float(e[a].quantile(.25)), 3),
        q75=round(float(e[a].quantile(.75)), 3)) for a in ANALYTES])
    det.to_csv(out_detection, sep="\t", index=False)

    rows = []
    for a in ANALYTES:
        before, after = pairs(e, a)
        d = after - before
        W, p = wilcoxon(d)
        est, lo, hi = hodges_lehmann(d)
        rows.append(dict(analyte=a, pairs=len(d),
                         pairs_detected_both=int(((before > 0) & (after > 0)).sum()),
                         median_before=round(float(np.median(before)), 3),
                         median_after=round(float(np.median(after)), 3),
                         hodges_lehmann=round(est, 3), ci95_low=round(lo, 3),
                         ci95_high=round(hi, 3), W=W, p=p))
    P = pd.DataFrame(rows)
    P["padj_BH"] = bh(P.p)
    P.to_csv(out_paired, sep="\t", index=False)

    rows = []
    for frac in (0.0, 0.5, 0.99):
        ps = []
        for a in ANALYTES:
            before, after = pairs(e, a)
            low = np.concatenate([before, after])
            low = low[low > 0].min()
            before = np.where(before == 0, frac * low, before)
            after = np.where(after == 0, frac * low, after)
            ps.append(wilcoxon(after - before)[1])
        for a, p, q in zip(ANALYTES, ps, bh(ps)):
            rows.append(dict(substituted_fraction_of_lowest=frac, analyte=a, p=p, padj_BH=q))
    pd.DataFrame(rows).to_csv(out_substitution, sep="\t", index=False)
    print(P.to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:])
