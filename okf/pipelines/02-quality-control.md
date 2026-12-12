---
type: Pipeline
title: "Stage 02-quality-control: FastQC and MultiQC"
license: CC-BY-4.0
schema:input: "the FASTQ files in data/raw/; config/samples.tsv"
schema:output: "results/tables/fastqc-metrics.tsv; results/tables/quality-summary.tsv"
---

# Stage 02-quality-control: FastQC and MultiQC

Rules `fastqc`, `multiqc` and `fastqc_metrics`. FastQC 0.12.1 runs on every FASTQ file and MultiQC 1.33 gathers the reports; `fastqc-metrics.py` reads `fastqc_data.txt` inside each report and writes one row per file, plus a summary with the number of sequencing runs and the shortest and longest reads.

In a targeted amplicon panel every read of an amplicon starts at the same position, so FastQC flags duplication, overrepresented sequences and per-base sequence content for every file. Those flags are expected and are not used to exclude libraries; base quality, adapter content and read length are what matter. `results/tables/quality-summary.tsv` gives the number of files failing base quality and the highest adapter content.

Verified on the authors' server: the table equals the one produced for the article, file by file and metric by metric.
