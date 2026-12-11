# data/

Raw paired-end reads (two FASTQ files per library) are deposited in GEO **GSE351338** (BioProject PRJNA1545874) and become public once the article is published. Library names in GEO are the public keys of `config/samples.tsv` (`HX-S…`). Stage `01-data` will download them to `data/raw/`, which git ignores, and check their MD5 checksums.

Clinical variables are not distributed. With authorization, place the table in `data/clinical/` (also ignored by git), where the stages that use it will look for it.
