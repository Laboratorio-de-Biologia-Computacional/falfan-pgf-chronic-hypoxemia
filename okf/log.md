# Log

Reverse chronological order.

## 2026-12-14 — stage 04-aligner-benchmark: copies of each amplicon

- `amplicon_copies` aligns each amplicon to the genome with minimap2 in splice mode. The eight copies (five LDHA pseudogenes, EGLN1P1, COPS5P1 and HBD) are at the authors' positions with the same identities; LDHAP7 96.3% and all LDHA copies at 92.6% or more, as in the Results.

## 2026-12-14 — stage 04-aligner-benchmark: recovery against a direct count

- `direct_count` counts each amplicon in the FASTQ files by the first 15 bases of the reads, without aligning; it equals the authors' count to within 11 reads over 60.9 million. `recovery_by_aligner`: mean recovery 0.88 to 1.27 for the eight aligners of the article, as stated; GSNAP 0.72 and bowtie2 0.14 to 0.16, reported to the authors. Both rules ran with Snakemake on the authors' server and give the same files.

## 2026-12-14 — stage 04-aligner-benchmark: the panel by aligner

- `panel_by_aligner` summarizes the counts of stage 03 by aligner. NOS1 and NOS2 equal the Results for the nine aligners of the analysis; the LDHA range of the Results (0.02% to 4.1%) is not reproduced (0.05% to 3.6% in the amplicon unit) and is reported to the authors. Recovery against the reads, products outside the panel and pseudogene identity are pending.

## 2026-12-12 — stage 05-differential-expression: influence of each patient verified

- Each patient removed in turn, with all of their samples, in the main configuration and every aligner, for five contrasts. Every fit has the same significance and n as in the analysis of the authors.
- The summary gives the worst case among tied patients, chosen by the adjusted p-value, and how many patients are tied; the earlier summary broke ties by the order of the patient keys.

## 2026-12-12 — stage 05-differential-expression: multiverse verified

- DESeq2 over every contrast and every combination of counting unit, gene universe, normalization, aligner and demographic adjustment. The claims table has the same claims, configurations, verdicts and sample counts as the analysis of the article; effect sizes and adjusted p-values differ only in the fourth decimal, where the counts of stage 03 differ by a few read pairs.
- Age, sex and hypoxemia grade come from a clinical table that is not versioned; the rule stops if it is missing. The influence of each patient, the sensitivity models and the PCA are still to be added.

## 2026-12-12 — stage 03-alignment: counting verified

- Counting per amplicon and per Ensembl gene, run on the BAM files produced for the article; the alignment rules are written but not rerun. Genes outside the panel go to a separate table that the differential analysis does not read.
- featureCounts runs with one thread, because with several threads its count of ambiguous read pairs changes between runs. A few cells therefore differ by a few read pairs from the authors' matrices, which were counted with eight threads.

## 2026-12-12 — stage 02-quality-control verified

- FastQC 0.12.1 and MultiQC 1.33 in the environment built from `envs/quality-control.yml`; the metrics equal those produced for the article, file by file. The summary confirms the number of sequencing runs and the read length stated in the Methods.

## 2026-12-12 — stage 01-data verified

- The raw reads are checked against their GEO checksums, read pairs, runs and flow cells; all libraries pass on the deposited files. The read pairs of the participant libraries equal those of the study design.

## 2026-12-11 — the repository starts

- Skeleton by stages, licenses, citation, the sample table with the public GEO keys and its data dictionary, and the panel coordinates on GRCh38. Stages are added after their outputs are checked against the article.
