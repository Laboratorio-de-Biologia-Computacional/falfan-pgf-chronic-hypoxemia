# 04-aligner-benchmark

Compares the aligners: what each one puts on the panel, recovery against the reads, and products outside the panel.

**Status: verified. All the scripts of this stage ran with Snakemake on the authors' server.**

| Script | Rule | Output |
|---|---|---|
| `panel-by-aligner.py` | `panel_by_aligner` | `results/tables/panel-by-aligner.tsv` |
| `direct-count.py` | `direct_count` (and `index_genome`) | `results/tables/direct-amplicon-counts.tsv`, `direct-count-summary.tsv` |
| `recovery-by-aligner.py` | `recovery_by_aligner` | `results/tables/recovery-by-aligner.tsv` |
| `amplicon-copies.py` | `amplicon_fasta`, `amplicon_alignments`, `amplicon_copies` | `results/tables/amplicon-copies.tsv` |
| `off-panel-stacks.py` | `off_panel_stacks` | `results/tables/off-panel-stacks.tsv` |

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
- The range of LDHA in the Results of the accepted article, 0.05% to 3.6% of the panel reads, equals the range in the amplicon unit. In the gene unit it is 0.27% to 4.0%. The submitted manuscript gave 0.02% to 4.1%, which these counts did not reproduce; the authors corrected it before acceptance.

## Recovery against a direct count of the reads

`direct-count.py` counts the reads of each amplicon in the FASTQ files without aligning them. The reads of an amplicon panel start at a position fixed by the primers, so the first 15 bases of a read tell which amplicon it comes from. The script builds each amplicon from the genome and the exon blocks of the panel BED, indexes all its 15-mers in both orientations, and assigns each read by its first 15 bases, retrying with one substitution when there is no exact match. The two ANGPT1 amplicons share most of their sequence and are one unit, as in the SAF of stage 03. Read pairs are the mean of the reads assigned from R1 and from R2. Between 96.8% and 99.6% of the reads of each file fall in the panel.

`recovery-by-aligner.py` divides, library by library, the read pairs each aligner assigns to the panel by the direct count, and gives the mean, median, range and the ratio of the totals.

### Checked against the article

- The direct count equals the one the authors computed with the AmpliSeq manifest instead of the genome: the totals per amplicon differ by at most 11 reads over 60.9 million.
- Mean recovery per library: 0.88 (segemehl) to 1.27 (BWA) for eight of the nine aligners of the analysis, as stated in the Results.
- GSNAP recovers 0.72 in the amplicon unit with a unique assignment.
- bowtie2: 0.14 as the mean per library and 0.16 as the ratio of the totals.
- The accepted article does not give the GSNAP value and gives 15% for bowtie2. The authors sent the correction with the proofs (0.72 for GSNAP and 14% for bowtie2); this section will be checked again against the published version.

## Copies of each amplicon in the genome

`amplicon-copies.py` writes the sequence of each amplicon, minimap2 aligns it to the whole genome in splice mode and reports every alignment, and the script gives one row per alignment with its identity, (M − NM) / M over the aligned bases, and the genes of the annotation at that place. In splice mode the amplicon finds its own gene across the intron as the primary alignment, and contiguous copies of the spliced sequence, which is what a processed pseudogene is, as secondary ones.

Three amplicons have a copy elsewhere: EGLN1 (EGLN1P1, 90.4%), COPS5 (COPS5P1, 88.6%) and HBB (HBD, 99.0% over 95 bases). LDHA has five, all processed pseudogenes: LDHAP7 (96.3%), LDHAP3, LDHAP2, LDHAP4 and LDHAP1 (92.6%).

### Checked against the article

- LDHAP7 matches the LDHA amplicon at 96.3% identity and all five copies at 92.6% or more, as stated in the Results.
- The eight copies are at the same positions and with the same identities as in the authors' table.

## Products outside the panel

`off-panel-stacks.py` looks, in the HISAT2 alignments, for the signature of an amplicon outside the panel: many reads that start at the same base. It counts the primary alignments of every library by their start, leaving out the panel amplicons and 500 bases around them, groups starts less than 500 bases apart into stacks, and keeps those with 100 reads or more. For each stack it gives the reads, the libraries and the assay controls with reads, the share of reads at the most frequent start, the median MAPQ, the reads chimeric with HBB, the genes there and the panel primer that best pairs within 200 bases of that start, scored by the bases that match from its 3' end.

The table holds four kinds of stacks, which its columns tell apart:

- copies of panel amplicons (the LDHA pseudogenes, HBD, EGLN1P1): a panel primer pairs over all 15 bases;
- ribosomal and mitochondrial RNA (chromosome 21 short arm, unplaced contigs, MT): low MAPQ or few reads at one start;
- the 3' end of HBB beyond its amplicon;
- products with a fixed start, MAPQ 60 and no copy of an amplicon: RAP1GAP2, TENT5C, CASZ1, SLC24A4, and four more that the article does not describe (see below).

### Checked against the article

- RAP1GAP2: 20,971 reads in the 96 libraries, 98.2% at one start, MAPQ 60; no panel primer pairs 10 bases or more from its 3' end. The article gives 20,972 reads.
- TENT5C: 701 reads in 77 libraries, from the HMOX1 forward primer, whose last 13 of 15 bases pair 7 bases upstream of the start; none in the assay controls. The article gives 703 reads, and 85 chimeric with HBB where this script finds 68. The two counts look at the same product, a TENT5C fragment joined to the start of the HBB amplicon, from different sides. The article counts the reads whose own sequence crosses the junction and ends in a short soft clip from HBB (13 bases, most of them from the HBB reverse primer). In TENT5C all 68 here come from the other criterion, the mate on the HBB amplicon: those clips are shorter than the 15 bases this script requires, so it finds none of them. A short fragment shows the junction inside the read, a long one between the two mates, so the two counts overlap only in part and neither is the total.
- CASZ1: 130 reads in 41 libraries, HMOX1 forward primer (13 of 15), present in the four assay controls.
- SLC24A4: 113 reads in 35 libraries, EPO forward primer (13 of 15), 63 bases from the start.
- Four other stacks have the same signature and a primer that pairs 10 to 14 bases from its 3' end: near ZNF254 on chromosome 19 (1,606 reads in 91 libraries, EPAS1 reverse primer), LINC01456 on chromosome X (970 in 50, HMOX1 forward), RPL18A (478 in 66, COPS5 forward) and LRRC14 (122 in 41, EPO forward). The accepted article describes four products; the authors added these four with the proofs.
