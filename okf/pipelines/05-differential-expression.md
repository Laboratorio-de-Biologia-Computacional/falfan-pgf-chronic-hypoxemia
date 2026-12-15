---
type: Pipeline
title: "Stage 05-differential-expression: multiverse of differential expression"
license: CC-BY-4.0
schema:input: "results/counts/<aligner>/amplicons.tsv and panel-genes.tsv; config/samples.tsv; data/clinical/covariates.tsv (not versioned)"
schema:output: "results/tables/multiverse-claims.tsv; results/tables/influence-summary.tsv; results/tables/sensitivity-summary.tsv; results/tables/pca-components.tsv; pca-variance.tsv; pca-associations.tsv; pca-agreement.tsv; results/tables/permutation-summary.tsv; results/tables/multiple-testing.tsv; results/differential/ (not versioned)"
---

# Stage 05-differential-expression: multiverse of differential expression

Rule `multiverse` fits DESeq2 to every contrast of the study (`contrasts.R`) under every combination of the analysis decisions that the article examines (`multiverse.R`): the counting unit (amplicon or gene), the gene universe (all panel genes or only the well-covered ones), the normalization (the panel without HBB or three reference genes), the aligner, and the adjustment for age and sex in the cross-sectional contrasts. Each claim — one gene in one contrast — gets the fraction of configurations in which it is significant, and is called robust when that fraction reaches three quarters.

Technical replicates of a library are summed before fitting. Patients sampled at both times enter the paired contrasts as their own block; the cross-sectional contrasts use one time point per patient, and the claims table reports how the verdict changes when the deepest library, the shallowest one or every library is used instead.

Rule `influence` removes each patient in turn, with all of their samples, and fits the main configuration again in every aligner (`influence.R`). For each claim it reports the worst case without one patient and how many patients, each removed alone, make the claim fall as far: a claim that falls without any one of several patients does not rest on a single person.

Age, sex and hypoxemia grade come from a clinical table that the repository does not version (`data/README.md`). Without it the rule `multiverse` stops and says which file is missing; `influence` does not need it.

Verified on the authors' server against the analysis of the article: the same claims, configurations, verdicts and sample counts. Effect sizes and adjusted p-values differ only where the counts of stage 03 differ by a few read pairs. The leave-one-patient-out fits equal those of the authors, with the same significance in every fit; the summary breaks ties between patients by the adjusted p-value rather than by the order of the patient keys.

Rule `sensitivity` (`sensitivity.R`) fits the five cross-sectional contrasts with age and sex, body-mass index, the HBB share of each library, and all together, on the same samples. Compared fit by fit with the authors' analysis: same n and same significance in all 8,100 fits; 28 of the 30 rows of Table S4 identical and the other two differ in the rounding of a median that falls on the half.

Rules `pca` and `pca_associations` compute the PCA of the 92 libraries in every aligner, raw and with the sequencing run removed (protecting diagnosis by time point), and test which variables go with each of the first four components. Compared with the authors' analysis: same explained variance, 395 of 396 associations with the same verdict (the other differs because one control lacked a clinical diagnosis in their table), and with STAR the components and p-values of Figure 1.

Rule `permutation` (`permutation.R`) gives p-values of the main configuration that do not rest on the negative binomial model: 2,000 permutations of the labels that respect the design, refitted in every aligner, with Benjamini-Hochberg and the maxT of Westfall and Young. Its statistics and p-values equal the authors' analysis; in the follow-up against the controls PGF has a permutation p-value of 0.019 (Benjamini-Hochberg 0.152).

Rule `multiple_testing` (`multiple-testing.py`) corrects across the 210 tests that the article reports. Compared with the authors' analysis, it showed that their correction had pooled the four sample conventions into one family; with one family of 210 tests, PGF has adjusted p-values 0.134 and 0.144 instead of 0.150 and 0.180, no test crosses 0.05, and the article was corrected.
