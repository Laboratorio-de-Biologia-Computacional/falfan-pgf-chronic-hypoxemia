# 02-quality-control

FastQC on every FASTQ file, a MultiQC report over all of them, and a readable table of the FastQC results with a summary of the sequencing.

**Status: verified.** Run on the authors' server with FastQC 0.12.1 and MultiQC 1.33 in the environment built from `envs/quality-control.yml`. The table equals, file by file and metric by metric, the one the authors produced for the article; the summary (`quality-summary.tsv`) gives the number of sequencing runs and the read length stated in the Methods.

| Script | Rule | Output |
|---|---|---|
| — | `fastqc` | `results/qc/fastqc/*_fastqc.zip` (not versioned) |
| — | `multiqc` | `results/qc/multiqc.html` (not versioned) |
| `fastqc-metrics.py` | `fastqc_metrics` | `results/tables/fastqc-metrics.tsv`, `results/tables/quality-summary.tsv` |

## Reading the results in a targeted panel

High duplication and overrepresented sequences are expected in an amplicon panel, not a defect: every read of an amplicon starts at the same position, so FastQC flags the duplication and sequence-content modules. What matters is base quality, adapter content and read length. The reads were aligned without trimming.
