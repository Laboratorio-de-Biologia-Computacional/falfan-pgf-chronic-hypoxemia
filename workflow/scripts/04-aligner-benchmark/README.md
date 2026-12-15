# 04-aligner-benchmark

Compares the aligners: what each one puts on the panel, recovery against the reads, and products outside the panel.

**Status: the panel by aligner, the recovery against a direct count of the reads and the copies of each amplicon in the genome are verified; the products outside the panel are pending.**

| Script | Rule | Output |
|---|---|---|
| `panel-by-aligner.py` | `panel_by_aligner` | `results/tables/panel-by-aligner.tsv` |
| `direct-count.py` | `direct_count` (and `index_genome`) | `results/tables/direct-amplicon-counts.tsv`, `direct-count-summary.tsv` |
| `recovery-by-aligner.py` | `recovery_by_aligner` | `results/tables/recovery-by-aligner.tsv` |
| `amplicon-copies.py` | `amplicon_fasta`, `amplicon_alignments`, `amplicon_copies` | `results/tables/amplicon-copies.tsv` |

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

## Recovery against a direct count of the reads

`direct-count.py` counts the reads of each amplicon in the FASTQ files without aligning them. The reads of an amplicon panel start at a position fixed by the primers, so the first 15 bases of a read tell which amplicon it comes from. The script builds each amplicon from the genome and the exon blocks of the panel BED, indexes all its 15-mers in both orientations, and assigns each read by its first 15 bases, retrying with one substitution when there is no exact match. The two ANGPT1 amplicons share most of their sequence and are one unit, as in the SAF of stage 03. Read pairs are the mean of the reads assigned from R1 and from R2. Between 96.8% and 99.6% of the reads of each file fall in the panel.

`recovery-by-aligner.py` divides, library by library, the read pairs each aligner assigns to the panel by the direct count, and gives the mean, median, range and the ratio of the totals.

### Checked against the article

- The direct count equals the one the authors computed with the AmpliSeq manifest instead of the genome: the totals per amplicon differ by at most 11 reads over 60.9 million.
- Mean recovery per library: 0.88 (segemehl) to 1.27 (BWA) for the eight aligners the article reports, as stated in the Results.
- GSNAP, which the article leaves out of this measure, recovers 0.72 in the amplicon unit with a unique assignment. Reported to the authors.
- bowtie2: 0.14 as the mean per library and 0.16 as the ratio of the totals; the article says 15%.

## Copies of each amplicon in the genome

`amplicon-copies.py` writes the sequence of each amplicon, minimap2 aligns it to the whole genome in splice mode and reports every alignment, and the script gives one row per alignment with its identity, (M − NM) / M over the aligned bases, and the genes of the annotation at that place. In splice mode the amplicon finds its own gene across the intron as the primary alignment, and contiguous copies of the spliced sequence, which is what a processed pseudogene is, as secondary ones.

Three amplicons have a copy elsewhere: EGLN1 (EGLN1P1, 90.4%), COPS5 (COPS5P1, 88.6%) and HBB (HBD, 99.0% over 95 bases). LDHA has five, all processed pseudogenes: LDHAP7 (96.3%), LDHAP3, LDHAP2, LDHAP4 and LDHAP1 (92.6%).

### Checked against the article

- LDHAP7 matches the LDHA amplicon at 96.3% identity and all five copies at 92.6% or more, as stated in the Results.
- The eight copies are at the same positions and with the same identities as in the authors' table.
