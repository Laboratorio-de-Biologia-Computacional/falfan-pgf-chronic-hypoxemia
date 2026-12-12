# 03-alignment

Aligns every library to the whole GRCh38 genome with each of ten aligners, and counts read pairs per panel amplicon and per Ensembl gene.

**Status: counting verified; alignment rules not rerun.** The counting rules were run on the authors' server on the BAM files the authors produced for the article, one per aligner and library. Their tables have the same amplicons, genes and libraries as the authors' count matrices, and the same counts except in a few cells (see *Why featureCounts runs with one thread*). The alignment rules reproduce the commands and parameters of those BAM files, but they have not been rerun for this repository: aligning every library with the ten aligners takes about 30 hours on a shared server, and segemehl alone needs about 60 GB of memory.

| Script | Rule | Output |
|---|---|---|
| `align.sh` | `align`, `align_bench` | `results/alignments/<aligner>/<library>.bam` (not versioned) |
| — | `count_amplicons` | read pairs per panel amplicon |
| — | `count_genes` | read pairs per Ensembl gene, against the whole annotation |
| `tidy-counts.py` | `tidy_amplicons`, `tidy_genes` | `results/counts/<aligner>/amplicons.tsv`, `panel-genes.tsv`, `off-target-genes.tsv` and their summaries |

## Alignment

The reads are not trimmed. They are aligned to the whole genome, not to the amplicons: a reference restricted to the amplicons would force every read onto the most similar target and hide the reads that belong to a pseudogene, which is the question this panel raises for LDHA, HBB and their pseudogenes. Every step that could depend on the aligner is repeated with the ten aligners of `config/config.yaml`; the differential analysis (stage 05) leaves bowtie2 out.

The indexes are built from the Ensembl 115 GRCh38 primary assembly and its annotation (paths in `config/config.yaml`). The STAR index uses a splice-junction overhang of 75, the maximum read length minus one. Software versions are in `envs/alignment.yml` and `envs/alignment-bench.yml`, and the exact environments of the authors' server in `envs/server/`.

## Counting

featureCounts counts read pairs (`-p --countReadPairs`) with both ends aligned (`-B`), in two units:

- **Panel amplicon**, with a unique assignment: the unit the article reports.
- **Ensembl gene**, against the whole annotation, keeping multi-mapping reads and overlapping features (`-M -O`): the second counting unit of the multiverse.

### Why featureCounts runs with one thread

With several threads, featureCounts does not always return the same count. To count read pairs (`-p`) it has to bring the two mates of each pair together. In a BAM sorted by name they are next to each other; in a BAM sorted by coordinate, which is how the alignment rules leave every BAM, featureCounts pairs them again itself, chunk by chunk, and with several threads the order of the chunks changes from run to run. This matters only when the pairing is ambiguous, as with segemehl, which writes several records for a split read. On the same segemehl BAM file, four runs with eight threads gave two different HBB counts, two read pairs apart; runs with one thread always gave the same count; and the same file sorted by name gave a third, stable count with eight threads.

So that this does not happen again, the counting rules use one thread (`-T 1`). Sorting the BAM files by name would also give a stable count, but a different one, and the two ways must not be mixed. When two featureCounts tables differ by a few reads in an abundant gene, repeat the count with one thread before looking for another cause.

The authors' matrices were counted with eight threads. Counted again with one thread, a few cells differ from them by a few read pairs, in both counting units and mostly in very abundant genes such as HBB. Stage 05 checks whether these differences change any result of the article.

## Panel genes and off-target genes

The gene-level counts are split into two tables after counting:

- `panel-genes.tsv`: the genes the panel was designed for (`config/panel/panel-genes-ensembl115.tsv`). This is the only gene table the differential analysis (stage 05) reads.
- `off-target-genes.tsv`: every other gene with at least one read pair in any library: pseudogenes, antisense genes and neighbouring genes that receive reads meant for a target. It is kept for a separate, exploratory analysis, next to the products outside the panel of stage 04, and never enters the differential analysis of the panel genes.

Counting against the whole annotation and splitting afterwards keeps the panel-gene counts identical to those of the article: with `-O`, a read that overlaps a target and a neighbouring gene counts for both, so counting against the panel genes alone would change them. Some genes have no name in Ensembl 115 and are kept by their identifier.
