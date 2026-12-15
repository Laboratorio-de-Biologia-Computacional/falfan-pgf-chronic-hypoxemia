# data/

Raw paired-end reads (two FASTQ files per library) are deposited in GEO **GSE351338** (BioProject PRJNA1545874) and become public once the article is published. Library names in GEO are the public keys of `config/samples.tsv` (`HX-S…`). Place them in `data/raw/`, which git ignores; stage `01-data` checks them against the checksums registered in GEO.

Clinical variables are not distributed. With authorization, place the table in `data/clinical/` (also ignored by git), where the stages that use it will look for it.

`data/clinical/covariates.tsv` is tab-separated, one row per library of the differential design:

| Column | Content |
|---|---|
| `library` | public key, as in `config/samples.tsv` |
| `sex` | `female` or `male` |
| `age` | years |
| `hypoxemia_grade` | `Mild` or `Moderate` for patients, empty for controls |
| `bmi` | body-mass index, kg/m²; used only by the sensitivity models of stage 05 |

Stage `05-differential-expression` stops with a message if the table is missing: the verdicts of the article include age and sex as a lever of the multiverse and three contrasts by sex or grade, so they cannot be reproduced without it.
