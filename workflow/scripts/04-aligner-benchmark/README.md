# 04-aligner-benchmark

Compares the aligners: what each one puts on the panel, recovery against the reads, and products outside the panel.

**Status: the panel by aligner, from the counts of stage 03, is verified; recovery against a direct count of the reads, the products outside the panel and the identity of the LDHA pseudogenes are pending.**

| Script | Rule | Output |
|---|---|---|
| `panel-by-aligner.py` | `panel_by_aligner` | `results/tables/panel-by-aligner.tsv` |

## The panel by aligner

One row per aligner, over the 96 sequenced libraries (assay controls included), from the amplicon and gene counts of stage 03:

- read pairs on the panel, in the amplicon unit with a unique assignment, and the share of the pairs featureCounts saw that were assigned;
- the share of the panel that goes to HBB, and to LDHA in each counting unit;
- read pairs and libraries with reads for NOS1 and NOS2, the two genes that could not be measured;
- the amplicons that received no read pair.

bowtie2 is in the table but marked as not used in the analysis: with its settings, only about 15% of the read pairs it saw were assigned to the panel.

LDHA shows why every result is repeated with each aligner. Its reads are shared with processed pseudogenes; some aligners keep them on LDHA and others give them to the pseudogenes. In the amplicon unit, which only counts uniquely assigned reads, LDHA goes from 0.05% of the panel (segemehl) to 3.6% (HISAT2); in the gene unit, which keeps multi-mapping reads, the range is narrower.

### Checked against the article

- NOS1 and NOS2, read pairs and libraries with reads for each of the nine aligners of the analysis: all 36 values equal those in the Results.
- The range of LDHA in the Results (0.02% to 4.1% of the panel reads) is **not** reproduced by these counts: they give 0.05% to 3.6% (amplicon unit) and 0.27% to 4.0% (gene unit). The range is reported to the authors to be corrected or traced to its source.
