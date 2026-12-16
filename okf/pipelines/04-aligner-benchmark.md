---
type: Pipeline
title: "Stage 04-aligner-benchmark: what each aligner puts on the panel and how much it recovers"
license: CC-BY-4.0
schema:input: "results/counts/<aligner>/amplicons.tsv, panel-genes.tsv and amplicons-summary.tsv (stage 03); the HISAT2 alignments; the FASTQ files in data/raw/; the GRCh38 genome and the Ensembl 115 annotation; config/panel/"
schema:output: "results/tables/panel-by-aligner.tsv; direct-amplicon-counts.tsv; direct-count-summary.tsv; recovery-by-aligner.tsv; amplicon-copies.tsv; off-panel-stacks.tsv"
---

# Stage 04-aligner-benchmark: what each aligner puts on the panel and how much it recovers

Rule `panel_by_aligner` (`panel-by-aligner.py`) summarizes, for each of the ten aligners, the read pairs on the panel, the share that goes to HBB and to LDHA in each counting unit, the reads of NOS1 and NOS2, and the amplicons without reads. bowtie2 is listed but not used in the analysis.

Verified: the NOS1 and NOS2 values of the nine aligners of the analysis equal those in the Results of the article. The LDHA range in the Results of the accepted article (0.05% to 3.6%) equals the range in the amplicon unit; the submitted manuscript gave 0.02% to 4.1%, which the authors corrected.

Rule `direct_count` (`direct-count.py`) counts the reads of each amplicon directly in the FASTQ files by their first 15 bases, without an aligner; rule `recovery_by_aligner` divides the pairs of each aligner by that count, library by library. The direct count equals the authors' to within 11 reads over 60.9 million, and the mean recovery of the eight aligners the article reports goes from 0.88 to 1.27, as stated. GSNAP recovers 0.72 and bowtie2 0.14; the accepted article does not give the GSNAP value and gives 15% for bowtie2, and the authors sent both corrections with the proofs.

Rules `amplicon_fasta`, `amplicon_alignments` and `amplicon_copies` (`amplicon-copies.py`, minimap2 in splice mode) list every place of the genome that matches each amplicon. LDHA has five processed pseudogenes, LDHAP7 at 96.3% identity and all at 92.6% or more, as stated in the article.

Rule `off_panel_stacks` (`off-panel-stacks.py`) finds stacks of reads that start at the same base outside the panel and the primer that may have made each. RAP1GAP2, TENT5C, CASZ1 and SLC24A4 are reproduced with their primers; the read counts differ by one or two, and the chimeras of TENT5C with HBB are 68 where the article says 85. Four more stacks with the same signature (near ZNF254, LINC01456, RPL18A and LRRC14) are not in the accepted article; the authors added them with the proofs.
