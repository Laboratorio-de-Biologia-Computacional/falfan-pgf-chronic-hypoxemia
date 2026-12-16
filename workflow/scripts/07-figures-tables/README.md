# 07-figures-tables

Figures and supplementary tables of the article, drawn from the tables of the earlier stages.

**Status: verified.**

| Script | Rule | Writes |
|---|---|---|
| `figure-1.py` | `figure_1` | `results/figures/figure-1.png`; the caption figures in `results/tables/figure-1-caption.tsv` |
| `figure-2.py` | `figure_2` | `results/figures/figure-2.png`; the plotted values in `results/tables/figure-2-data.tsv` |
| `figure-s1.py` | `figure_s1` | `results/figures/figure-s1.png`; every number of the diagram in `results/tables/figure-s1-numbers.tsv` |
| `figure-s2.py` | `figure_s2` | `results/figures/figure-s2.png`; one row per diagnosis in `results/tables/figure-s2-data.tsv` |
| `tables.py` | `supplementary_tables` | `results/tables/table-s1.tsv`, `table-s2.tsv`, `table-s4.tsv`; the numbers the table notes quote in `table-notes.tsv` |
| `common.py` | — | colours, the format checks of the journal and the normalized count of a gene, shared by the figures |

Table S3 is `config/immunoassays.tsv` itself (stage 06), so no rule rebuilds it.

## Format

The figures follow the instructions of Cells: 600 dpi, 170 mm wide, 8-bit RGB without an alpha channel, all panels in one image, a hyphen and not a dash, a decimal point, and a thousands comma from five digits on; `common.check_text` stops the rule if a label breaks one of these. Each rule also writes a TIFF copy for the journal, which is not versioned (`.gitignore`). The text is set in Arial, or in Liberation Sans where Arial is not installed; the two have the same metrics, so the layout does not change.

## What each figure draws

- **Figure 1** plots the PCA of stage 05 (`pca-components.tsv`, STAR, sequencing run removed) coloured by diagnosis and by time point. The sign of a principal component is arbitrary; each one is oriented so that the HBB fraction decreases along it, which is the orientation of the article.
- **Figure 2** draws the PGF count of each biological sample: STAR counts per amplicon divided by the DESeq2 median-of-ratios size factor of the 92 libraries, with HBB left out of the size factors, as in the model. A sample sequenced twice is drawn as the mean of its two normalized libraries. The brackets carry the adjusted p-value of the main configuration (`multiverse-claims.tsv`).
- **Figure S1** is the analysis workflow. Every number in it is read from the repository and the script stops if the numbers do not add up.
- **Figure S2** is panel (c) of Figure 2 opened by diagnosis. Below each panel is the smallest fold change the paired contrast could detect with 80% power at a two-sided 5%, 2^((z 0.975 + z 0.80) × SE), with SE the median standard error of the log2 fold change across the nine aligners in the main configuration of the multiverse grid.

## What each table holds

- **Table S1**: the 30 analysed targets in the six contrasts of the Results, with the median log2 fold change and adjusted p-value across the nine aligners (`multiple-testing.tsv`). Where the adjusted p-value is below 0.05, the bracket gives how many analysis configurations also reach it (`multiverse-claims.tsv`). Targets are ordered by their smallest adjusted p-value; those below 0.20 are the ones in Table 2 of the main text.
- **Table S2**: the 210 tests with the correction within each contrast and over all 210, ordered by the latter, and the block of each test (1, adjusted p below 0.05; 2, nominal p below 0.05 with a detectable fold change of at most 2; 3, nominal p below 0.05 with less power; 4, no nominal signal).
- **Table S4**: PGF in the six sensitivity models of each cross-sectional contrast, median and range across the nine aligners, from the per-aligner fits of stage 05 (`sensitivity-by-model.csv.gz`).

## Verification

Run on the authors' server and compared with the figures and the supplementary workbook submitted in the second round of review.

- **Figure 1**: the coordinates equal those of the authors' figure to within 5 × 10⁻⁶, with the signs of both components reversed (hence the orientation rule above). Variance (18.7% and 13.8%) and the caption p-values are the same.
- **Figure 2**: the 88 plotted values equal the authors' to the fourth decimal, group by group; the brackets give the same adjusted p-values (0.046, 0.021, 0.979). The horizontal jitter of the points inside a box differs, because it follows the order of the rows and the public identifiers sort differently.
- **Figure S1**: every number is the same. Two boxes break a line one word earlier or later.
- **Figure S2**: same patients, rises and adjusted p-values in each diagnosis; detectable fold changes 4.87, 1.97 and 22.78 against 4.87, 1.97 and 22.80, printed as 4.9, 2.0 and 22.8 in both.
- **Table S4**: identical cell by cell (30 rows).
- **Table S2**: the 210 tests match one to one. Samples, aligner counts, configuration counts and blocks are identical. The other numbers differ at most in the fourth decimal (largest: 0.0004 in the adjusted p-value over 210 tests), where the counts of stage 03 differ. Tests tied on the adjusted p-value over 210 tests are listed in a different order.
- **Table S1**: four cells, in three targets (HIF1A, NOX1 and PDGFA), differ by 0.001 in the adjusted p-value. Here the counts are not the cause: the adjusted p-values of those cells are the same as the authors' to the fourth decimal (0.794520, 0.117530, 0.801516 and 0.456499 in Table S2), and the submitted workbook rounded them twice, first to four decimals and then to three. This table rounds them once (0.795, 0.118, 0.802 and 0.456), as Table 2 of the main text does for the two HIF1A cells. Every other cell is identical. POLR2A and ACE, tied at 0.771, swap places. The ten targets marked for Table 2 are the same.
- **Notes**: the numbers the notes of the three tables quote are the same: the samples per contrast, ten targets in Table 2, 2, 21 and 187 tests in blocks 1, 2 and 4, none below 0.05 over the 210 tests, and no target other than PGF significant with five or more aligners in any sensitivity model.

To make these comparisons without rounding twice, `multiple-testing.tsv` (stage 05) now keeps six significant digits instead of four; its values are otherwise unchanged.
