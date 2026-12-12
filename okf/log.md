# Log

Reverse chronological order.

## 2026-12-12 — stage 02-quality-control verified

- FastQC 0.12.1 and MultiQC 1.33 in the environment built from `envs/alignment.yml`; the metrics equal those produced for the article, file by file. The summary confirms the number of sequencing runs and the read length stated in the Methods.

## 2026-12-12 — stage 01-data verified

- The raw reads are checked against their GEO checksums, read pairs, runs and flow cells; all libraries pass on the deposited files. The read pairs of the participant libraries equal those of the study design.

## 2026-12-11 — the repository starts

- Skeleton by stages, licenses, citation, the sample table with the public GEO keys and its data dictionary, and the panel coordinates on GRCh38. Stages are added after their outputs are checked against the article.
