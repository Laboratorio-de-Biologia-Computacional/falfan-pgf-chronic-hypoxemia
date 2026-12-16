# Log

Reverse chronological order.

## 2026-12-16 — stage 04-aligner-benchmark: checked against the accepted article

- The LDHA range of the accepted article (0.05% to 3.6%) equals the amplicon unit of `panel_by_aligner`; the earlier range (0.02% to 4.1%) noted on 2026-12-14 was corrected by the authors before acceptance.
- The GSNAP recovery (0.72), the bowtie2 recovery (14%) and the four further off-panel products were sent by the authors as corrections with the proofs. The stage README and node say so; they will be checked again against the published version.

## 2026-12-15 — stage 07-figures-tables verified

- Figures 1, 2, S1 and S2 and Tables S1, S2 and S4 are drawn from the tables of stages 05 and 06; each figure writes the values it draws to a table. Compared with the submitted figures and workbook: the same values in every figure, Table S4 identical, and Tables S1 and S2 equal up to the fourth decimal where the counts of stage 03 differ.
- `multiple-testing.tsv` now keeps six significant digits instead of four, so that the tables built on it do not round twice. Its values are otherwise unchanged.
- On the compute server the figures use Liberation Sans, which has the metrics of Arial.

## 2026-12-15 — stage 05-differential-expression verified

- `permutation` finished and equals the authors' analysis in every contrast and gene; PGF in the follow-up against the controls: permutation p-value 0.019, Benjamini-Hochberg 0.152.
- `multiverse` was run again together with `multiple_testing`: the whole grid is identical to the earlier run and `multiverse-claims.tsv` is byte-identical. `multiple-testing.tsv` gives PGF 0.134 and 0.144 over the 210 tests. Stage 05 is complete.

## 2026-12-15 — stage 06-protein verified

- The paired test of the immunoassays and the protein–transcript correlations, from Table S3 of the article (`config/immunoassays.tsv`), so the stage needs no private data. Every estimate, interval and p-value equals the authors' analysis.

## 2026-12-14 — stage 05-differential-expression: corrections over all the tests; permutation running

- `multiple_testing` corrects across the 210 tests of the article within one configuration and one aligner. The authors' correction had pooled the four sample conventions into one family; with 210 tests PGF has adjusted p-values 0.134 and 0.144 instead of 0.150 and 0.180. No test crosses 0.05 and the article was corrected.
- `permutation` (2,000 permutations × 5 contrasts × 9 aligners) is running; its first permutations reproduce the authors' statistics exactly.
- Correction: the previous entry called stage 05 complete. It is not complete until the permutation p-values are verified.

## 2026-12-14 — stage 05-differential-expression: PCA; stage complete

- `pca` and `pca_associations`: PCA in every aligner, raw and with the run removed. Explained variance equal to the authors'; 395 of 396 associations with the same verdict; Figure 1 (STAR, run removed: 18.7% and 13.8%) and its caption p-values reproduced. With SubJunc the run is still associated with PC1 after the adjustment.

## 2026-12-14 — stage 05-differential-expression: sensitivity models

- `sensitivity` adds age, sex, body-mass index and the HBB share to the cross-sectional contrasts on the same samples. Same n and significance as the authors' analysis in all 8,100 fits; Table S4 reproduced (28 of 30 rows identical, two differ in the rounding of a median on the half). The clinical table needs a `bmi` column (data/README.md).

## 2026-12-14 — stage 04-aligner-benchmark: products outside the panel

- `off_panel_stacks` scans the HISAT2 alignments for stacks of reads with a fixed start outside the panel. The four products of the article are found with the same primers (TENT5C and CASZ1 from the HMOX1 forward primer, SLC24A4 from the EPO forward primer, none for RAP1GAP2). Differences reported to the authors: 20,971 and 701 reads instead of 20,972 and 703; 68 TENT5C reads chimeric with HBB instead of 85; four more stacks with the same signature that the article does not describe. Stage 04 is complete.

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
