---
type: Pipeline
title: "Stage 03-alignment: alignment to GRCh38 and counting"
license: CC-BY-4.0
schema:input: "the FASTQ files in data/raw/; the GRCh38 genome and the Ensembl 115 annotation; config/panel/"
schema:output: "results/counts/<aligner>/amplicons.tsv; panel-genes.tsv; off-target-genes.tsv; and their summaries"
---

# Stage 03-alignment: alignment to GRCh38 and counting

Rules `align` and `align_bench` align every library to the whole GRCh38 genome with ten aligners (`align.sh`). Rules `count_amplicons` and `count_genes` count read pairs with featureCounts in two units: the panel amplicon, with a unique assignment, and the Ensembl gene, against the whole annotation and keeping multi-mapping reads and overlaps. `tidy-counts.py` writes the tables with the public library keys.

The gene counts are split in two tables. `panel-genes.tsv` holds the genes the panel was designed for and is the only gene table the differential analysis reads. `off-target-genes.tsv` holds every other gene with reads (pseudogenes, antisense and neighbouring genes) for a separate, exploratory analysis.

featureCounts runs with one thread: with several threads, the way it pairs mates in a coordinate-sorted BAM can change from run to run, and so can the count of a few read pairs when the pairing is ambiguous.

Verified on the authors' server for counting only, on the BAM files produced for the article: the tables have the same amplicons, genes and libraries as the authors' matrices, and the same counts except in a few cells that differ by a few read pairs. The alignment rules have not been rerun for this repository.
