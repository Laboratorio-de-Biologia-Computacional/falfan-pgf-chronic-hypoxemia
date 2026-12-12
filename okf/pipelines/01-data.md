---
type: Pipeline
title: "Stage 01-data: checking the raw reads"
license: CC-BY-4.0
schema:input: "config/raw-reads.tsv; config/samples.tsv; the FASTQ files in data/raw/"
schema:output: "results/tables/raw-reads-check.tsv"
---

# Stage 01-data: checking the raw reads

Rule `check_raw_reads` runs `workflow/scripts/01-data/check-raw-reads.py`. Before any other stage reads the FASTQ files, it confirms that they are the files deposited in GEO ([GSE351338](../datasets/geo-gse351338.md)) and that they belong to the libraries the sample table says.

What it checks, per library: the MD5 checksum of R1 and R2 against the one registered in GEO; that R1 and R2 have the same number of reads; that the sequencing run and flow cell in the first read header are the ones in `config/samples.tsv`; and that the number of read pairs equals the one recorded in the study design (the assay controls have none recorded).

Why the header matters: the run is a covariate of the differential model, so a library assigned to the wrong run would bias every later contrast. Reading it from the FASTQ ties the covariate to the data instead of to a spreadsheet.

Verified on the authors' server with the deposited files: every check passed for every library.
