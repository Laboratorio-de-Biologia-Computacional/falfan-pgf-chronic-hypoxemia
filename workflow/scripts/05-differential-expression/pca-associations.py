#!/usr/bin/env python3
"""Which variables go with each principal component, and in how many aligners.

For every matrix (raw, run_removed), aligner, variable and component (PC1-PC4 of pca.R): Kruskal-Wallis for
categorical variables (sequencing run, group, diagnosis, sex, time point) and
Spearman for continuous ones (depth, HBB fraction, age, body-mass index, arterial
oxygen saturation and pressure). A variable is associated when p < 0.05; the
agreement table counts in how many aligners. Categories with fewer than three
libraries are left out of the test, and continuous variables need ten libraries.

The clinical table (data/README.md) supplies sex, age, bmi, sao2 and pao2; without
it the clinical variables are skipped and the technical ones are still tested.

Usage:
  pca-associations.py <pca-components.tsv> <samples.tsv> <clinical.tsv> <associations.tsv> <agreement.tsv>
"""
import sys
from pathlib import Path

import pandas as pd
from scipy import stats

CATEGORICAL = ["run", "group", "diagnosis", "sex", "time"]
CONTINUOUS = ["depth", "hbb_fraction", "age", "bmi", "sao2", "pao2"]
PCS = ["PC1", "PC2", "PC3", "PC4"]


def main():
    components, samples, clinical, out_assoc, out_agree = sys.argv[1:6]
    c = pd.read_csv(components, sep="\t")
    s = pd.read_csv(samples, sep="\t", dtype={"run": str})
    x = c.merge(s[["library", "run", "group", "diagnosis", "time"]], on="library", how="left")
    if Path(clinical).exists():
        cl = pd.read_csv(clinical, sep="\t")
        x = x.merge(cl[[k for k in ["library", "sex", "age", "bmi", "sao2", "pao2"] if k in cl]],
                    on="library", how="left")
    else:
        print(f"no clinical table at {clinical}: clinical variables skipped")
    rows = []
    for (mx, aligner), g in x.groupby(["matrix", "aligner"]):
        for var in CATEGORICAL:
            if var not in g:
                continue
            for pc in PCS:
                groups = [v[pc].values for _, v in g.dropna(subset=[var]).groupby(var) if len(v) >= 3]
                if len(groups) >= 2:
                    rows.append(dict(matrix=mx, aligner=aligner, variable=var, kind="categorical", pc=pc,
                                     p=stats.kruskal(*groups).pvalue, n=int(g[var].notna().sum())))
        for var in CONTINUOUS:
            if var not in g:
                continue
            for pc in PCS:
                d = g[[var, pc]].dropna()
                if len(d) >= 10:
                    rows.append(dict(matrix=mx, aligner=aligner, variable=var, kind="continuous", pc=pc,
                                     p=stats.spearmanr(d[var], d[pc]).pvalue, n=len(d)))
    a = pd.DataFrame(rows)
    a["significant"] = a.p < 0.05
    a["p"] = a.p.map(lambda v: f"{v:.4g}")
    a.to_csv(out_assoc, sep="\t", index=False)
    agree = (a.pivot_table(index=["matrix", "variable", "kind"], columns="pc", values="significant",
                           aggfunc="sum").astype(int).reset_index())
    agree["aligners"] = a.aligner.nunique()
    order = {v: i for i, v in enumerate(CATEGORICAL + CONTINUOUS)}
    agree = agree.sort_values(["matrix", "variable"], key=lambda v: v.map(order) if v.name == "variable" else v)
    agree.to_csv(out_agree, sep="\t", index=False)
    print(agree.to_string(index=False))


if __name__ == "__main__":
    main()
