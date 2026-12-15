# config/

## samples.tsv — data dictionary

One row per sequenced library. Written by the authors' export script from the study design; do not edit by hand.

| Column | Type | Meaning |
|---|---|---|
| `library` | text | Public library key, as in GEO (`HX-S…`). |
| `person` | text | Public person key (`HX-P…`); the same person sampled twice has the same key. `NA` for assay controls. |
| `gsm` | text | GEO sample accession. |
| `group` | text | `CONTROL` (healthy control), `CASE_OSA`, `CASE_COPD`, `CASE_ILD`, or `ASSAY_CONTROL` (assay control without blood RNA, not part of the differential design). |
| `diagnosis` | text | `CONTROL`, `OSA` (obstructive sleep apnea), `COPD` (chronic obstructive pulmonary disease) or `ILD` (interstitial lung disease). `NA` for assay controls. |
| `time` | text | `BEFORE` (baseline, before supplemental oxygen), `AFTER` (one month after) or `CONTROL` (healthy controls, sampled once). `NA` for assay controls. |
| `run` | integer | Sequencing run. |
| `flowcell` | text | Illumina MiSeq flow cell. |
| `technical_replicate` | true/false | `True` if the biological sample was sequenced twice; the two libraries are summed before the analysis. |
| `read_pairs` | integer | Read pairs of the library. `NA` for assay controls. |
| `in_differential_design` | true/false | `True` for the libraries of participants used in the differential analysis. |
| `patient_has_both_times` | true/false | `True` if the patient has a library before and after oxygen. |

## raw-reads.tsv

One row per FASTQ file: `library`, `read` (`R1` or `R2`), `file` (name in GEO) and `md5` (checksum registered in GEO). Stage `01-data` checks the files against it.

## immunoassays.tsv — data dictionary

One row per blood measurement of the five circulating proteins and hemoglobin: 86 measurements of 61 participants. It is Table S3 of the article, written by the authors' export script; do not edit by hand.

| Column | Type | Meaning |
|---|---|---|
| `libraries` | text | Library or libraries (`HX-S…`, separated by `;`) sequenced from the blood of this visit; `NA` if the visit was not sequenced. |
| `person` | text | Public person key (`HX-P…`), as in `samples.tsv`. |
| `group` | text | `Case` or `Control`. |
| `diagnosis` | text | `OSA`, `COPD`, `ILD` or `Control`. |
| `time` | text | `BEFORE`, `AFTER` or `CONTROL`, from the record of the immunoassay. |
| `HIF1A_pg_mL`, `VEGF_pg_mL`, `EPAS1_pg_mL` | number | Concentration in pg/mL; `0` is a non-detection. |
| `EPO_mIU_mL` | number | Erythropoietin in mIU/mL; `0` is a non-detection. |
| `EGLN1_ng_mL` | number | EGLN1 in ng/mL. |
| `hemoglobin_g_dL` | number | Blood hemoglobin in g/dL. |
| `note` | text | How the measurement was matched to its library when the record and the sample table disagree. |

## config.yaml

`raw_dir`, the folder with the raw FASTQ files (default `data/raw`); `verify_checksums`, whether to compare each file with its GEO checksum (default `true`); and `threads`.

## panel/

Coordinates of the panel on GRCh38, computed by the authors from the Illumina AmpliSeq design (manifest IAA23289_1). Chromosome names follow Ensembl (`1`, not `chr1`).

| File | Format | Content |
|---|---|---|
| `panel-GRCh38-amplicons.bed` | BED12 | One row per amplicon, with its exon blocks. |
| `panel-GRCh38-amplicons.saf` | SAF | The same blocks, for featureCounts; one `GeneID` per amplicon. |
| `panel-GRCh38-targets.bed` | BED6 | Target region of each block: the amplicon without the 15 bases of primer flank at each end. |
