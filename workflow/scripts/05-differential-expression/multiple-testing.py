#!/usr/bin/env python3
"""The 210 tests of the study with the two multiplicity corrections, and the power.

The adjusted p-value of the multiverse is Benjamini-Hochberg within each contrast
(the 30 genes). The article also reports it across all the tests of the study:
the 30 genes in the seven contrasts it reports (the six comparisons of the
Results and the paired comparison restricted to the patients whose two samples
were sequenced in the same run), 210 tests. The family is one configuration of
the multiverse in one aligner; the seven contrasts are not independent (the
diagnosis subgroups are subsets of the baseline cases and all share the
controls), so correcting across 210 is conservative.

For every contrast and gene, in the main configuration (panel amplicon, genes
with any read, size factors from the panel without HBB, no demographics,
technical replicates summed), the medians across aligners and in how many
aligners each p-value is below 0.05; and the smallest change detectable with 80%
power, 2.80 x the standard error of the log2 fold change (z 0.975 + z 0.80).

Input:  results/differential/multiverse-grid.csv.gz (rule multiverse)
Output: results/tables/multiple-testing.tsv, one row per contrast and gene

Usage: multiple-testing.py <multiverse-grid.csv.gz> <multiple-testing.tsv>
"""
import sys

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

SEVEN = ["AFTER_vs_CONTROL", "OSA_baseline_vs_CONTROL", "BEFORE_vs_CONTROL",
         "COPD_baseline_vs_CONTROL", "ILD_baseline_vs_CONTROL",
         "paired_AFTER_vs_BEFORE", "paired_without_split_pairs"]
# one family = one configuration of the multiverse in one aligner
CONFIGURATION = ["unit", "universe", "normalization", "demographics", "sample_convention", "aligner"]
MAIN = dict(unit="panel_amplicon", universe="wide_any_read", normalization="panel_without_HBB",
            demographics=False, sample_convention="replicates_summed")
Z = 1.96 + 0.84


def main():
    grid, out = sys.argv[1:3]
    g = pd.read_csv(grid)
    g = g[g.contrast.isin(SEVEN)].copy()
    missing = set(SEVEN) - set(g.contrast)
    if missing:
        sys.exit(f"contrasts missing from the grid: {sorted(missing)}")
    g["padj_all_tests"] = np.nan
    for _, f in g.groupby(CONFIGURATION):
        ok = f.pvalue.notna()
        g.loc[f.index[ok], "padj_all_tests"] = multipletests(f.loc[ok, "pvalue"], method="fdr_bh")[1]
    m = g
    for k, v in MAIN.items():
        m = m[m[k] == v]
    family = m.groupby("aligner").pvalue.count()
    assert (family == len(SEVEN) * 30).all(), f"families of {sorted(set(family))} tests, expected 210"
    t = m.groupby(["contrast", "gene"]).agg(
        n_samples=("n_samples", "first"), aligners=("aligner", "nunique"),
        base_mean=("baseMean", "median"), log2fc=("log2FoldChange", "median"),
        lfc_se=("lfcSE", "median"), p=("pvalue", "median"),
        padj_contrast=("padj", "median"), padj_all_tests=("padj_all_tests", "median"),
        aligners_p=("pvalue", lambda s: int((s < 0.05).sum())),
        aligners_padj_contrast=("padj", lambda s: int((s < 0.05).sum())),
        aligners_padj_all_tests=("padj_all_tests", lambda s: int((s < 0.05).sum()))).reset_index()
    t["min_detectable_fold"] = 2 ** (Z * t.lfc_se)
    t["contrast"] = pd.Categorical(t.contrast, SEVEN, ordered=True)
    t = t.sort_values(["contrast", "p"])
    for c in ["base_mean", "log2fc", "lfc_se", "min_detectable_fold"]:
        t[c] = t[c].round(4)
    for c in ["p", "padj_contrast", "padj_all_tests"]:
        t[c] = t[c].map(lambda v: f"{v:.4g}")
    t.to_csv(out, sep="\t", index=False)
    print(t[t.gene == "PGF"].to_string(index=False))
    print(f"significant across the 210 tests (median): {(t.padj_all_tests.astype(float) < 0.05).sum()}")


if __name__ == "__main__":
    main()
