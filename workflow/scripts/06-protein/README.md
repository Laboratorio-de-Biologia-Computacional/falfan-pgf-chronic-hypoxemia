# 06-protein

Paired tests of the immunoassays and protein–transcript correlations.

**Status: verified.**

| Script | Rule | Output |
|---|---|---|
| `paired.py` | `protein_paired` | `results/tables/protein-detection.tsv`, `protein-paired.tsv`, `protein-paired-substitution.tsv` |
| `correlations.py` | `protein_transcript` | `results/tables/protein-transcript.tsv`, `protein-transcript-by-run.tsv`, `protein-run.tsv` |

## Input

`config/immunoassays.tsv` is Table S3 of the article. It has the measurements of HIF1A, VEGF, EPO, EGLN1 and EPAS1 by immunoassay and of blood hemoglobin, keyed by the public person and library keys. A concentration of 0 is a non-detection. Two measurements of the same person and time point are averaged into one.

## Paired test

The paired test uses the 25 participants measured before and one month after oxygen.

- **Test.** Non-detections are left-censored values with no logarithm, so the test is the Wilcoxon signed-rank test on the paired differences. Zero differences are dropped (Wilcoxon's method).
- **p-value.** With zero or tied differences the exact distribution does not apply. The p-value uses the normal approximation with the tie correction and without continuity correction. This is fixed in the code because scipy ≥ 1.13 uses the exact distribution by default, even with ties.
- **Effect size.** The Hodges-Lehmann estimator, the median of the Walsh averages, with its distribution-free 95% interval.
- **Correction.** Benjamini-Hochberg across the six analytes.

A pair with a non-detection at only one time point has a difference that depends on the value given to the non-detection. `protein-paired-substitution.tsv` repeats the test with 0, half and 0.99 times the lowest detected concentration of each analyte.

## Protein against transcript

**Matching.** Each measurement is matched to the libraries of the same person and time point in `config/samples.tsv`; 84 of 86 match, because two visits were not sequenced.

**Expression.** As in the differential analysis, the libraries of one person and time point are summed. The sums are normalized with the median of ratios of DESeq2, from the STAR counts of stage 03. Every panel gene except HBB is a control gene. The HBB fraction is HBB over all the panel counts.

**Pairs.** Seven pairs are tested: each protein with its transcript, VEGF with VEGFA and with VEGFB, and blood hemoglobin with the HBB fraction.

**Run.** VEGF protein, the transcripts and the HBB fraction all change with the sequencing run. `protein-run.tsv` shows this with Kruskal-Wallis, also within the controls alone. The run therefore confounds the correlation.

**Outputs.**

- `protein-transcript.tsv` gives, for each pair:
  - the raw Spearman correlation;
  - the partial rank correlation on the run;
  - the partial rank correlation on the run and the HBB fraction.

  The partial correlation is the Pearson correlation of the residuals of the ranks, with n − 2 − k degrees of freedom. Benjamini-Hochberg is applied across the seven pairs.
- `protein-transcript-by-run.tsv` gives the correlation within each run, without a model.

The two time points of a person are not independent, so these p-values are optimistic.

## Verification

Compared with the authors' analysis, which started from the laboratory's own record of the immunoassays:

- **Paired test.** The pairs, Hodges-Lehmann estimates, intervals, W statistics, p-values and adjusted p-values of the six analytes are the same to machine precision.
- **Substitution.** The p-values are the same; only EPO (0.049 to 0.052) and EPAS1 (0.590 to 0.664) change.
- **Correlations.** n, ρ and p-values are the same in all three: raw, partial on the run, and partial on the run and the HBB fraction.
- **By run and against the run.** The values within each run and against the run are the same.
