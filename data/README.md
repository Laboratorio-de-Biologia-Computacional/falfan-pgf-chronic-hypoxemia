# data/

Raw paired-end reads (two FASTQ files per library) are deposited in GEO **GSE351338** (BioProject PRJNA1545874) and become public once the article is published. Library names in GEO are the public keys of `config/samples.tsv` (`HX-S…`). Place them in `data/raw/`, which git ignores; stage `01-data` checks them against the checksums registered in GEO.

Clinical variables are not distributed. With authorization, place the table in `data/clinical/` (also ignored by git), where the stages that use it will look for it.
