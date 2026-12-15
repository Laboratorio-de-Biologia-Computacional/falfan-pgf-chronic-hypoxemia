#!/usr/bin/env python3
"""Supplementary Tables S1, S2 and S4 of the article, from the tables of stage 05.

Table S3 is config/immunoassays.tsv itself, so it is not rebuilt here.

Table S1, the 30 analysed targets in the six contrasts of the Results: for each one the
median log2 fold change and adjusted p-value across the nine aligners of the main
configuration (multiple-testing.tsv), and, where the adjusted p-value is below 0.05,
how many of the analysis configurations also reach it (multiverse-claims.tsv). Mean
normalized count and detectable fold change are the medians across the seven contrasts
of the study. Targets are ordered by their smallest adjusted p-value in the six
contrasts; those below 0.20 are the ones printed in Table 2 of the main text.

Table S2, the 210 tests (30 targets in seven contrasts) with the correction within each
contrast and over all 210, ordered by the latter. Block: 1, adjusted p below 0.05 in
its contrast; 2, nominal p below 0.05 and detectable fold change at most 2; 3, nominal
p below 0.05 with less power; 4, no nominal signal.

Table S4, PGF in the six sensitivity models of each cross-sectional contrast: median
and range across the nine aligners of the log2 fold change and the adjusted p-value,
from the per-aligner fits of stage 05 (sensitivity-by-model.csv.gz).

table-notes.tsv holds the numbers that the notes of the three tables quote.

Inputs:  results/tables/multiple-testing.tsv, multiverse-claims.tsv,
         sensitivity-summary.tsv, results/differential/sensitivity-by-model.csv.gz,
         config/panel/panel-GRCh38-amplicons.saf
Outputs: results/tables/table-s1.tsv, table-s2.tsv, table-s4.tsv, table-notes.tsv

Usage: tables.py <multiple-testing> <claims> <sensitivity-summary> <sensitivity-detail>
                 <saf> <s1> <s2> <s4> <notes>
"""
import sys

import pandas as pd

S1_CONTRASTS = [("COPD_baseline_vs_CONTROL", "COPD vs. control"),
                ("OSA_baseline_vs_CONTROL", "OSA vs. control"),
                ("ILD_baseline_vs_CONTROL", "ILD vs. control"),
                ("BEFORE_vs_CONTROL", "Before vs. control"),
                ("paired_AFTER_vs_BEFORE", "After vs. before"),
                ("AFTER_vs_CONTROL", "After vs. control")]
S2_LABEL = {"AFTER_vs_CONTROL": "after vs control",
            "OSA_baseline_vs_CONTROL": "OSA baseline vs control",
            "ILD_baseline_vs_CONTROL": "ILD baseline vs control",
            "COPD_baseline_vs_CONTROL": "COPD baseline vs control",
            "BEFORE_vs_CONTROL": "before vs control",
            "paired_without_split_pairs": "paired, split pairs dropped",
            "paired_AFTER_vs_BEFORE": "paired after vs before"}
S4_CONTRASTS = ["OSA_baseline_vs_CONTROL", "AFTER_vs_CONTROL", "BEFORE_vs_CONTROL",
                "COPD_baseline_vs_CONTROL", "ILD_baseline_vs_CONTROL"]
MODELS = [("M0_reference", "Reference", "~ run + group"),
          ("M1_age_sex", "+ age, sex", "~ run + sex + age + group"),
          ("M2_bmi", "+ BMI", "~ run + BMI + group"),
          ("M3_age_sex_bmi", "+ age, sex, BMI", "~ run + sex + age + BMI + group"),
          ("M4_hbb", "+ HBB fraction", "~ run + HBB fraction + group"),
          ("M5_all", "All covariates", "~ run + sex + age + BMI + HBB fraction + group")]
TABLE2_BELOW = 0.20
ROBUST_ALIGNERS = 5


def signed(x):
    s = f"{x:+.2f}"
    return "0.00" if s in ("+0.00", "-0.00") else s


def table_s1(m, claims, saf):
    ids = set(pd.read_csv(saf, sep="\t").GeneID)
    amplicon = {i.split("_")[-1]: i for i in ids}
    rows = []
    for gene, g in m.groupby("gene"):
        g = g.set_index("contrast")
        r = {"Panel amplicon": amplicon[gene], "Gene": gene,
             "Mean normalized count": round(float(g.base_mean.median()), 1),
             "Detectable fold-change": round(float(g.min_detectable_fold.median()), 2)}
        best = min(float(g.loc[c].padj_contrast) for c, _ in S1_CONTRASTS)
        r["Shown in Table 2"] = "Yes" if best < TABLE2_BELOW else "-"
        for c, label in S1_CONTRASTS:
            t = g.loc[c]
            cell = f"{signed(t.log2fc)} ({t.padj_contrast:.3f})"
            if t.padj_contrast < 0.05:
                k = claims[(claims.contrast == c) & (claims.gene == gene)].iloc[0]
                cell += f" [{int(k.n_significant)}/{int(k.n_configurations)}]"
            r[label] = cell
        r["_order"] = best
        rows.append(r)
    t = pd.DataFrame(rows).sort_values(["_order", "Gene"]).drop(columns="_order")
    return t


def table_s2(m, claims):
    k = claims.set_index(["contrast", "gene"])[["n_significant", "n_configurations"]]
    t = m.join(k, on=["contrast", "gene"])
    block = []
    for r in t.itertuples():
        if r.padj_contrast < 0.05:
            block.append("1 confirmatory")
        elif r.p >= 0.05:
            block.append("4 no nominal signal")
        elif r.min_detectable_fold <= 2:
            block.append("2 exploratory, with power")
        else:
            block.append("3 without power")
    out = pd.DataFrame({
        "Contrast": t.contrast.map(S2_LABEL), "Gene": t.gene,
        "Samples (n)": t.n_samples, "Mean normalized count": t.base_mean,
        "log2 fold-change": t.log2fc, "Nominal p-value": t.p,
        "Adjusted p-value, within contrast (30 tests)": t.padj_contrast,
        "Adjusted p-value, all 210 tests": t.padj_all_tests,
        "Aligners of 9 with nominal p < 0.05": t.aligners_p,
        "Aligners of 9 with adjusted p < 0.05": t.aligners_padj_contrast,
        "Configurations with adjusted p < 0.05": t.n_significant,
        "Configurations tested": t.n_configurations,
        "Detectable fold-change": t.min_detectable_fold, "Block": block})
    assert out.Contrast.notna().all() and len(out) == 210
    return out.sort_values(["Adjusted p-value, all 210 tests", "Nominal p-value"],
                           kind="mergesort")


def table_s4(detail):
    d = pd.read_csv(detail)
    d = d[d.gene == "PGF"]
    rows = []
    for c in S4_CONTRASTS:
        for key, name, design in MODELS:
            s = d[(d.contrast == c) & (d.model == key)]
            assert s.aligner.nunique() == len(s) == 9, (c, key, len(s))
            assert s.n.nunique() == 1, (c, key)
            lf, pa = s.log2FoldChange, s.padj
            rows.append({
                "Contrast": S2_LABEL[c], "Model": name, "Design": design,
                "Samples (n)": int(s.n.iloc[0]),
                "Cases / controls": f"{int(s.n_case.iloc[0])} / {int(s.n_control.iloc[0])}",
                "log2 fold-change, median (range)":
                    f"{lf.median():.2f} ({lf.min():.2f}–{lf.max():.2f})",
                "Adjusted p-value, median (range)":
                    f"{pa.median():.3f} ({pa.min():.3f}–{pa.max():.3f})",
                "Aligners of 9 with adjusted p < 0.05": int((pa < 0.05).sum())})
    return pd.DataFrame(rows)


def main(mt, claims_path, summary, detail, saf, s1, s2, s4, notes):
    m = pd.read_csv(mt, sep="\t")
    claims = pd.read_csv(claims_path, sep="\t")
    assert m.gene.nunique() == 30 and m.contrast.nunique() == 7

    t1 = table_s1(m, claims, saf)
    t1.to_csv(s1, sep="\t", index=False)
    t2 = table_s2(m, claims)
    t2.to_csv(s2, sep="\t", index=False)
    t4 = table_s4(detail)
    t4.to_csv(s4, sep="\t", index=False)

    sm = pd.read_csv(summary, sep="\t")
    n = m.drop_duplicates("contrast").set_index("contrast").n_samples
    rows = [("S1", f"n_{c}", int(n[c])) for c, _ in S1_CONTRASTS]
    rows.append(("S1", "shown_in_table_2", int((t1["Shown in Table 2"] == "Yes").sum())))
    rows += [("S2", f"block {b}", int(v)) for b, v in t2.Block.value_counts().items()]
    rows.append(("S2", "within_contrast_below_0.05",
                 int((m.padj_contrast < 0.05).sum())))
    rows.append(("S2", "all_210_below_0.05", int((m.padj_all_tests < 0.05).sum())))
    rows.append(("S4", "other_gene_cells_robust",
                 int(((sm.gene != "PGF") & (sm.significant_in >= ROBUST_ALIGNERS)).sum())))
    pd.DataFrame(rows, columns=["table", "item", "value"]).to_csv(notes, sep="\t",
                                                                   index=False)


if __name__ == "__main__":
    main(*sys.argv[1:10])
