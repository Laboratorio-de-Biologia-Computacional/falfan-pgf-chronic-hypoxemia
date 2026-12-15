---
type: Pipeline
title: "Stage 06-protein: circulating proteins before and after oxygen, and against their transcripts"
license: CC-BY-4.0
schema:input: "config/immunoassays.tsv (Table S3); config/samples.tsv; results/counts/star/amplicons.tsv (stage 03)"
schema:output: "results/tables/protein-detection.tsv; protein-paired.tsv; protein-paired-substitution.tsv; protein-transcript.tsv; protein-transcript-by-run.tsv; protein-run.tsv"
---

# Stage 06-protein: circulating proteins before and after oxygen, and against their transcripts

## Paired test

Rule `protein_paired` (`paired.py`) runs the paired test of the five immunoassays and blood hemoglobin in the 25 participants measured at both time points. It uses the Wilcoxon signed-rank test, the Hodges-Lehmann estimator with its distribution-free interval, and Benjamini-Hochberg across the six analytes. It also repeats the test with three values for the non-detections.

Compared with the authors' analysis, the estimates, intervals and p-values are identical. After oxygen:

| Analyte | Change | Unadjusted p | Adjusted p |
|---|---|---|---|
| EGLN1 | −0.88 ng/mL | 0.022 | 0.067 |
| Hemoglobin | −0.70 g/dL | 0.011 | 0.067 |

The substitution of the non-detections changes only EPO and EPAS1, as the article states.

## Protein against transcript

Rule `protein_transcript` (`correlations.py`) correlates each protein with its transcript in the 84 sequenced measurements, after summing the libraries of each person and time point. It gives the Spearman correlation raw, partial on the sequencing run, partial on the run and the HBB fraction, and within each run.

Compared with the authors' analysis, every value is identical.

| Pair | Raw ρ | ρ partial on the run |
|---|---|---|
| VEGF and VEGFB | −0.39 | −0.25 |
| VEGF and VEGFA | −0.02 | 0.28 |
| Hemoglobin and HBB fraction | | −0.39 |

VEGF and VEGFA are also positive within each run.

## Input

The input is Table S3, which is public with the article, so stage 06 runs without private data.
