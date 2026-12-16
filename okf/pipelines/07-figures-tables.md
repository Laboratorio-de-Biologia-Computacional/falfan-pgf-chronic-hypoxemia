---
type: Pipeline
title: "Stage 07-figures-tables: the figures and supplementary tables of the article"
license: CC-BY-4.0
schema:input: "results/tables/pca-components.tsv; pca-variance.tsv; pca-associations.tsv; multiverse-claims.tsv; multiple-testing.tsv; sensitivity-summary.tsv; results/counts/star/amplicons.tsv; results/differential/multiverse-grid.csv.gz and sensitivity-by-model.csv.gz (stage 05, not versioned); config/samples.tsv; config/immunoassays.tsv; config/panel/panel-GRCh38-amplicons.saf"
schema:output: "results/figures/figure-1.png; figure-2.png; figure-s1.png; figure-s2.png; results/tables/figure-1-caption.tsv; figure-2-data.tsv; figure-s1-numbers.tsv; figure-s2-data.tsv; table-s1.tsv; table-s2.tsv; table-s4.tsv; table-notes.tsv"
---

# Stage 07-figures-tables: the figures and supplementary tables of the article

## Figures

Rules `figure_1`, `figure_2`, `figure_s1` and `figure_s2` draw the four figures of the article in the format of Cells (600 dpi, 170 mm, 8-bit RGB). Each figure also writes the values it draws to a table, so that what the figure shows can be checked without reading pixels.

| Figure | What it shows | Checked against the submitted figure |
|---|---|---|
| 1 | PCA of the 92 libraries, STAR, run removed; PC1 18.7%, PC2 13.8% | coordinates equal to within 5 × 10⁻⁶ |
| 2 | PGF by diagnosis at baseline, by time point, and patient by patient; adjusted p 0.046, 0.021, 0.979 | 88 values equal to the fourth decimal |
| S1 | the analysis workflow | every number equal |
| S2 | PGF before and after by diagnosis; 5, 18 and 2 patients; detectable from 4.9×, 2.0× and 22.8× | same patients, p-values and detectable changes |

## Supplementary tables

Rule `supplementary_tables` writes Tables S1, S2 and S4. Table S3 is `config/immunoassays.tsv`. Table S4 is identical to the submitted one cell by cell. In Table S2 the 210 tests and their blocks match, and the numbers differ at most in the fourth decimal, where the counts of stage 03 differ. In Table S1 four cells differ by 0.001 in the adjusted p-value because the submitted workbook rounded them twice; here they are rounded once from the same values. The ten targets marked for Table 2 of the main text are the same.

Details of each comparison are in `workflow/scripts/07-figures-tables/README.md`.
