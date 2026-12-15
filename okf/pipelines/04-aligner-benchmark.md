---
type: Pipeline
title: "Stage 04-aligner-benchmark: what each aligner puts on the panel and how much it recovers"
license: CC-BY-4.0
schema:input: "results/counts/<aligner>/amplicons.tsv, panel-genes.tsv and amplicons-summary.tsv (stage 03); the FASTQ files in data/raw/; the GRCh38 genome and the Ensembl 115 annotation; config/panel/"
schema:output: "results/tables/panel-by-aligner.tsv; direct-amplicon-counts.tsv; direct-count-summary.tsv; recovery-by-aligner.tsv; amplicon-copies.tsv"
---

# Stage 04-aligner-benchmark: what each aligner puts on the panel and how much it recovers

Rule `panel_by_aligner` (`panel-by-aligner.py`) summarizes, for each of the ten aligners, the read pairs on the panel, the share that goes to HBB and to LDHA in each counting unit, the reads of NOS1 and NOS2, and the amplicons without reads. bowtie2 is listed but not used in the analysis.

Verified: the NOS1 and NOS2 values of the nine aligners of the analysis equal those in the Results of the article. The LDHA range in the Results is not reproduced by the counts of stage 03 and is reported to the authors.

Rule `direct_count` (`direct-count.py`) counts the reads of each amplicon directly in the FASTQ files by their first 15 bases, without an aligner; rule `recovery_by_aligner` divides the pairs of each aligner by that count, library by library. The direct count equals the authors' to within 11 reads over 60.9 million, and the mean recovery of the eight aligners the article reports goes from 0.88 to 1.27, as stated. GSNAP recovers 0.72; the article does not give it.

Rules `amplicon_fasta`, `amplicon_alignments` and `amplicon_copies` (`amplicon-copies.py`, minimap2 in splice mode) list every place of the genome that matches each amplicon. LDHA has five processed pseudogenes, LDHAP7 at 96.3% identity and all at 92.6% or more, as stated in the article.

Pending in this stage: the products outside the panel and their primers.
