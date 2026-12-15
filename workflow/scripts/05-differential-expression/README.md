# 05-differential-expression

Differential expression with DESeq2 across the multiverse of configurations, influence of each patient, sensitivity models, PCA, permutation p-values and the corrections over all the tests of the study.

**Status: verified.**

| Script | Rule | Output |
|---|---|---|
| `contrasts.R` | — | the study design and its contrasts, defined once |
| `multiverse.R` | `multiverse` | `results/tables/multiverse-claims.tsv`; the whole grid in `results/differential/multiverse-grid.csv.gz` (not versioned) |
| `influence.R` | `influence` | `results/tables/influence-summary.tsv`; every fit in `results/differential/influence-by-patient.csv.gz` (not versioned) |
| `sensitivity.R` | `sensitivity` | `results/tables/sensitivity-summary.tsv`; every fit in `results/differential/sensitivity-by-model.csv.gz` (not versioned) |
| `pca.R` | `pca` | `results/tables/pca-components.tsv`, `pca-variance.tsv` |
| `pca-associations.py` | `pca_associations` | `results/tables/pca-associations.tsv`, `pca-agreement.tsv` |
| `permutation.R` | `permutation` | `results/tables/permutation-summary.tsv`; every permutation in `results/differential/permutation-by-aligner.csv.gz` (not versioned) |
| `multiple-testing.py` | `multiple_testing` | `results/tables/multiple-testing.tsv` |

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

## Influence of each patient

The multiverse measures robustness to how the data are analysed, not to who is in them. `influence.R` removes each patient of a contrast in turn, with all of their samples, and fits the main configuration again in every aligner. The patient is removed rather than the sample: removing one sample of a patient with two leaves the other one in.

It runs on the contrasts of cases against controls at each time, sleep apnea against controls at each time and with both times, and the paired contrast. For each claim, `influence-summary.tsv` gives the result with everybody and the worst case without one patient: the patient whose removal leaves the claim significant in the fewest aligners and, among those tied there, the one that raises the median adjusted p-value the most. Several patients are usually tied, so the table also gives how many (`patients_at_minimum`): a claim that falls without any one of several patients does not rest on a single person. A claim *depends on one patient* when it is significant with everybody and in no aligner without that patient.

The patient keys are the public ones of `config/samples.tsv`. This step does not need the clinical table.

## Sensitivity models

`sensitivity.R` fits the five cross-sectional contrasts of cases against controls (follow-up, baseline, and each diagnosis at baseline) with six models on the same samples, those with age, sex and body-mass index: the reference `~ run + group`, then age and sex, body-mass index, the three together, the share of HBB in the library, and all four. Continuous covariates are standardized within each contrast; the HBB share is computed in each aligner on the summed columns. The rest is the main configuration of the multiverse. `sensitivity-summary.tsv` gives, for every gene, contrast and model, the median log2 fold change and adjusted p-value across the nine aligners and in how many of them the gene is significant; Table S4 of the article is its PGF rows.

## Principal component analysis

`pca.R` computes a PCA of the 92 libraries in every aligner: amplicons reduced to the gene, genes with any read, size factors from the panel without HBB, variance-stabilizing transformation with the local fit, centred and not scaled. Each PCA is computed on the transformed matrix as it is (`raw`) and after removing the effect of the sequencing run (`run_removed`), the one Figure 1 draws with STAR. The run is removed as `limma::removeBatchEffect` does: each gene is fitted against run and the protected group (diagnosis by time point) together, and only the run part is subtracted, so that the difference between groups is not removed with it. This is possible because every run holds patients and controls.

A PCA needs one system of coordinates, but what comes out of it (which variables structure the libraries) is checked in every aligner, like the rest. Signs and order of the components are arbitrary in each fit, so `pca-associations.py` compares the association of each variable with PC1–PC4: Kruskal-Wallis for run, group, diagnosis, sex and time point; Spearman for depth, HBB fraction, age, body-mass index, arterial saturation and pressure of oxygen. `pca-agreement.tsv` counts in how many aligners each association has p < 0.05. The clinical variables come from the clinical table; without it the rest are still tested.

## Permutation p-values

The Wald p-values of DESeq2 assume that the negative binomial model is right. `permutation.R` compares the same statistic with its own distribution in these data. It permutes the labels 2,000 times, respecting the design: within each sequencing run for the cross-sectional contrasts, between patients when both time points are pooled, and before against after within each patient for the paired contrast. In every permutation it refits the main configuration in every aligner. The statistic of a gene is the absolute value of the median Wald statistic across aligners, and the p-value is (1 + b) / (B + 1), where b is the number of permutations with a statistic at least as large as the observed one. The p-values are adjusted across the genes of each contrast with Benjamini-Hochberg and, for the family-wise error rate, with the single-step maxT of Westfall and Young. Each permutation has its own seed, so the result does not depend on the number of cores. The rule is long: 2,000 permutations × 5 contrasts × 9 aligners.

## Corrections over all the tests

The adjusted p-values of the multiverse correct across the 30 genes of each contrast. The article also corrects across all the tests it reports: the 30 genes in seven contrasts (the six comparisons of the Results and the paired comparison restricted to the patients whose two samples were sequenced in the same run), 210 tests. `multiple-testing.py` applies Benjamini-Hochberg to those 210 tests within one configuration and one aligner, so that each family is exactly 210 tests, and gives the medians across aligners. It also gives, for every contrast and gene, the smallest change detectable with 80% power, 2.80 times the standard error of the log2 fold change. The seven contrasts are not independent, because the diagnosis subgroups are subsets of the baseline cases and all of them share the controls, so this correction is conservative.

## Clinical table

The demographics lever and three contrasts (interactions with sex, and mild against moderate hypoxemia) need the clinical table described in `data/README.md`. It is not public, so `multiverse` stops with a message when it is missing. In `AFTER_vs_BEFORE_unpaired`, which is only a comparison term for the paired contrast, age and sex are in the model in both branches of that lever, as in the article.

## Verification

Run on the authors' server on the count tables of stage 03, with the clinical table. The claims, their number of configurations, the number of significant configurations, the verdicts, the deciding choice and every n equal those of the article. The log2 fold changes and adjusted p-values of the main configuration differ at most in the fourth decimal, because a few counts differ by one or a few read pairs (see stage 03).

The sensitivity models were compared fit by fit with the authors' analysis (8,100 fits): the same n in every fit and the same significance in all of them; log2 fold changes differ at most by 0.002 and adjusted p-values by 0.001. Of the 30 rows of Table S4, 28 are identical; in the other two (ILD at baseline, reference and body-mass index) a median that falls on the half rounds the other way (−0.545 and 0.8455).

The PCA was compared with the authors' analysis: the explained variance of the four components equals theirs in every aligner (at most 0.0005 points apart), and of the 396 associations of the raw matrix, 395 have the same verdict. The other one (diagnosis on PC3 with SubJunc, p 0.048 here and 0.056 there) changes because one control had no clinical diagnosis in the authors' table and was left out of that test; here the diagnosis of every control is CONTROL, so diagnosis and group are the same variable. With STAR and the run removed, PC1 and PC2 explain 18.7% and 13.8% of the variance, and the thirteen associations that the authors compared before and after the adjustment (their table `pca-ajuste-de-corrida`) have the same p-values, including those cited in the caption of Figure 1. With SubJunc, run and depth are still associated with PC1 after the adjustment (p 0.019 and 0.008); its PC1 carries about half the variance in both matrices, unlike the other aligners.

The influence of each patient was compared fit by fit with the authors' analysis: the same fits, with the same significance and the same n in every one; adjusted p-values differ at most in the third decimal, for the same reason. The summary breaks ties between patients by the adjusted p-value; an earlier version broke them by the order of the patient keys, which has no meaning. Applied to the authors' fits, the worst case chooses the same patient as here for every claim.

The permutation p-values were compared with the authors' analysis: the same statistics, p-values, Benjamini-Hochberg and maxT in every contrast and gene. In the follow-up against the controls PGF has a permutation p-value of 0.019 (Benjamini-Hochberg 0.152).

The corrections over all the tests were compared with the authors' analysis. Every column matches except the adjustment over the 210 tests, which the authors had computed with the four sample conventions of the multiverse pooled into one family (480 to 840 tests instead of 210). With one family of 210 tests per configuration, PGF has adjusted p-values 0.134 and 0.144 in the two comparisons where it is significant within its contrast, instead of 0.150 and 0.180. No test crosses 0.05 either way, so the conclusion is the same; the article and its Table S2 were corrected before the second round of review.
