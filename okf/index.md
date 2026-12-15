# falfan-pgf-chronic-hypoxemia — knowledge layer

dc:title: "Differential transcriptomic profile in response to hypoxia among chronic lung diseases with supplemental oxygen — analysis code"
dc:creator: "Balderas-Martínez, Yalbi Itzel"
dc:contributor: "Falfán-Valencia, Ramcés; Pérez-Padilla, Rogelio; Mexican Translational Research Hypoxemia Working Group"
dc:publisher: "Laboratorio de Biología Computacional (LABBIC), Instituto Nacional de Enfermedades Respiratorias (INER)"
dc:date: "2026-12"
dc:type: "Software; Dataset; Text"
dc:language: "en"
dc:rights: "Code MIT; data and metadata CC0-1.0; documentation CC-BY-4.0"
dc:subject: "NCBITaxon:9606; hypoxia; amplicon panel; targeted RNA sequencing; supplemental oxygen"
dc:identifier: "github.com/Laboratorio-de-Biologia-Computacional/falfan-pgf-chronic-hypoxemia"
dc:relation: "https://padilla-hipoxia.labbic.com.mx (project website)"

Knowledge layer of the repository: what each dataset is, how each stage of the workflow works and why. It covers the seven stages of the workflow.

| If you want to know | Read |
|---|---|
| where the reads are | [GEO GSE351338](datasets/geo-gse351338.md) |
| how the raw reads are checked | [stage 01-data](pipelines/01-data.md) |
| how the read quality was checked | [stage 02-quality-control](pipelines/02-quality-control.md) |
| how the reads were aligned and counted | [stage 03-alignment](pipelines/03-alignment.md) |
| what each aligner puts on the panel and how much it recovers | [stage 04-aligner-benchmark](pipelines/04-aligner-benchmark.md) |
| how the differential expression was tested and how robust each claim is | [stage 05-differential-expression](pipelines/05-differential-expression.md) |
| how the circulating proteins were compared and matched to their transcripts | [stage 06-protein](pipelines/06-protein.md) |
| how the figures and supplementary tables of the article are drawn | [stage 07-figures-tables](pipelines/07-figures-tables.md) |
| what changed | [log](log.md) |
