---
type: Pipeline
title: "Stage 04-aligner-benchmark: what each aligner puts on the panel"
license: CC-BY-4.0
schema:input: "results/counts/<aligner>/amplicons.tsv, panel-genes.tsv and amplicons-summary.tsv (stage 03)"
schema:output: "results/tables/panel-by-aligner.tsv"
---

# Stage 04-aligner-benchmark: what each aligner puts on the panel

Rule `panel_by_aligner` (`panel-by-aligner.py`) summarizes, for each of the ten aligners, the read pairs on the panel, the share that goes to HBB and to LDHA in each counting unit, the reads of NOS1 and NOS2, and the amplicons without reads. bowtie2 is listed but not used in the analysis.

Verified: the NOS1 and NOS2 values of the nine aligners of the analysis equal those in the Results of the article. The LDHA range in the Results is not reproduced by the counts of stage 03 and is reported to the authors.

Pending in this stage: recovery against a direct count of the reads without alignment, the products outside the panel and their primers, and the identity between LDHA and its pseudogenes.
