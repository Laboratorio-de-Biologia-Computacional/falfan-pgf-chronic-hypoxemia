# 05-differential-expression

Differential expression with DESeq2 across the multiverse of configurations, influence of each patient, sensitivity models and PCA.

**Status: multiverse verified; influence, sensitivity models and PCA pending.**

| Script | Rule | Output |
|---|---|---|
| `contrasts.R` | — | the study design and its contrasts, defined once |
| `multiverse.R` | `multiverse` | `results/tables/multiverse-claims.tsv`; the whole grid in `results/differential/multiverse-grid.csv.gz` (not versioned) |

## The multiverse

With about thirty genes, several claims cross the significance threshold depending on how the analysis is configured. Instead of choosing one configuration, every combination of these processing choices is fitted:

- **Counting unit**: the panel amplicon, or the Ensembl gene (stage 03), both reduced to the gene.
- **Test universe**: the genes with any read, or those with at least ten read pairs in half of the libraries. Benjamini–Hochberg spreads over every test, so the same gene can get a different adjusted p-value in each.
- **Normalization**: size factors from the panel without HBB, which takes most of each library, or from the three reference genes of the panel.
- **Aligner**: every aligner of stage 03 except bowtie2, whose end-to-end mode recovers about 1 % of the median count per amplicon of the others.
- **Age and sex** in the cross-sectional models, as a check: they are balanced between cases and controls.

A claim (a gene in a contrast) is called *robust* when it is significant (adjusted p < 0.05) in at least three quarters of its configurations, and *robust in all* when it is significant in every one. `multiverse-claims.tsv` gives, for each claim, the fraction of configurations, the verdict, the processing choice that decides it when it is fragile, and the log2 fold change and adjusted p-value of the main configuration (panel amplicon, genes with any read, panel without HBB, no age and sex; median across aligners).

Body-mass index is not a lever: most cases have sleep apnea, so it is part of the case definition, and adjusting for it would adjust for the disease.

## Technical replicates

Some patients have two libraries of the same sample and time point. Their counts are summed into one column, which is their maximum-likelihood combination; summing is decided by argument, not by the result. The three other ways (keep the deeper library, keep the shallower one, keep both) are run as declared sensitivity and reported in separate columns, outside the verdict.

## Patients with two time points

Paired contrasts include the patient as a fixed effect. Contrasts that pool both time points against the controls sum the two samples of each patient, so that nobody counts twice; the same contrasts without that sum (`_uncollapsed`) are reported only as the measure of how much counting a patient twice would change the result.

## Clinical table

The demographics lever and three contrasts (interactions with sex, and mild against moderate hypoxemia) need the clinical table described in `data/README.md`. It is not public, so `multiverse` stops with a message when it is missing. In `AFTER_vs_BEFORE_unpaired`, which is only a comparison term for the paired contrast, age and sex are in the model in both branches of that lever, as in the article.

## Verification

Run on the authors' server on the count tables of stage 03, with the clinical table. The claims, their number of configurations, the number of significant configurations, the verdicts, the deciding choice and every n equal those of the article. The log2 fold changes and adjusted p-values of the main configuration differ at most in the fourth decimal, because a few counts differ by one or a few read pairs (see stage 03).
