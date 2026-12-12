# 01-data

Checks the raw reads before any other stage reads them.

**Status: verified.** Run on the authors' server with every FASTQ file deposited in GEO: every checksum equals the one registered in GEO, R1 and R2 have the same number of reads, the sequencing run and flow cell in each read header match `config/samples.tsv`, and the read pairs of every participant library equal the ones recorded in the study design (`results/tables/raw-reads-check.tsv`).

| Script | Rule | Output |
|---|---|---|
| `check-raw-reads.py` | `check_raw_reads` | `results/tables/raw-reads-check.tsv` |

## Getting the reads

The FASTQ files are deposited in GEO GSE351338 and become public once the article is published. Place them in the folder named by `raw_dir` in `config/config.yaml` (default `data/raw/`), with the names listed in `config/raw-reads.tsv` (`HX-S001_R1.fastq.gz`, …). Files obtained through SRA may be rewritten by SRA, so their checksums can differ from the deposited ones even when the reads are the same. In that case set `verify_checksums: false` in `config/config.yaml`: the stage then skips only the checksum comparison and still checks read pairs, runs and flow cells.
