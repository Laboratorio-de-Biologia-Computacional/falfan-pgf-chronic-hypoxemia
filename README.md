# falfan-pgf-chronic-hypoxemia

Code and workflow to reproduce the analysis of the article *Differential transcriptomic profile in response to hypoxia among chronic lung diseases with supplemental oxygen* (Cells, manuscript cells-4668415, accepted for publication).

Project website, in Spanish and English: <https://padilla-hipoxia.labbic.com.mx>.

[English](#english) · [Español](#español)

---

## English

### What this is

A targeted RNA panel (AmpliSeq for Illumina, hypoxia-related and reference genes) sequenced on an Illumina MiSeq, in whole blood from patients with chronic hypoxemia due to obstructive sleep apnea (OSA), chronic obstructive pulmonary disease (COPD) or interstitial lung disease (ILD), sampled before and one month after supplemental oxygen, and from healthy controls. Reads are aligned with several aligners, and the differential analysis is reported across a multiverse of analysis configurations.

### Project website

<https://padilla-hipoxia.labbic.com.mx> presents the study for a wider audience: samples and design, read quality, the panel, alignment and quantification, the products outside the panel, the differential expression, the limitations, and a browser of read coverage on the panel for every library, under the public identifiers of this repository. It is built from the authors' working repository; the numbers of the article are reproduced here.

### Workflow

```mermaid
flowchart LR
    geo[(GEO GSE351338<br/>raw reads)] --> s1[01-data<br/>checksums, read pairs,<br/>runs]
    cfg[/config/samples.tsv<br/>config/panel/] --> s1
    s1 --> s2[02-quality-control<br/>FastQC, MultiQC]
    s1 --> s3[03-alignment<br/>alignment to GRCh38,<br/>counts per amplicon<br/>and per gene]
    s3 --> s4[04-aligner-benchmark<br/>recovery and agreement]
    s3 --> s5[05-differential-expression<br/>DESeq2 multiverse]
    elisa[/config/immunoassays.tsv<br/>Table S3/] --> s6[06-protein<br/>paired tests,<br/>correlations]
    s3 --> s6
    s5 --> s7[07-figures-tables]
    s4 --> s7
    s6 --> s7
    s7 --> out[/article figures<br/>and tables/]
```

Cylinders are data, rectangles are stages, parallelograms are inputs and outputs of the repository; the clinical table that stage 05 needs is not public (see `data/README.md`).

### Stages

| Stage | What it does | Status |
|---|---|---|
| `01-data` | Checks the raw reads: checksums against GEO, read pairs, sequencing run and flow cell | verified |
| `02-quality-control` | FastQC and MultiQC; quality metrics per file and a summary of the sequencing | verified |
| `03-alignment` | Aligns the reads to GRCh38 with ten aligners and counts them per amplicon and per gene; genes outside the panel go to a separate table | counting verified |
| `04-aligner-benchmark` | Compares the aligners: what each puts on the panel, recovery against the reads, products outside the panel | verified |
| `05-differential-expression` | Sums the technical replicates; DESeq2 across the multiverse of configurations, influence of each patient, sensitivity models, PCA, permutation p-values, corrections over all the tests | verified |
| `06-protein` | Paired tests of the immunoassays and protein–transcript correlations | verified |
| `07-figures-tables` | Figures and supplementary tables of the article | verified |

### Repository layout

```
falfan-pgf-chronic-hypoxemia/
├── config/
│   ├── samples.tsv        one row per sequenced library (data dictionary in config/README.md)
│   ├── raw-reads.tsv      one row per FASTQ file, with its GEO checksum
│   ├── immunoassays.tsv   one row per immunoassay measurement (Table S3)
│   ├── config.yaml        folder of the raw reads and number of threads
│   └── panel/             panel coordinates on GRCh38 (BED, SAF)
├── envs/                  conda environments: alignment, R, Python
├── workflow/
│   ├── Snakefile
│   └── scripts/           one folder per stage, 01-data … 07-figures-tables
├── data/                  raw reads are downloaded here; not versioned
├── results/               counts/, tables/, figures/ written by the workflow
└── okf/                   knowledge layer (Open Knowledge Format)
```

### How to reproduce

1. Install [conda](https://docs.conda.io) and [Snakemake](https://snakemake.readthedocs.io).
2. Clone the repository and enter it.
3. Create the environments: `conda env create -f envs/quality-control.yml`, and the same for `alignment.yml`, `alignment-bench.yml`, `analysis-r.yml` and `analysis-py.yml`. With `snakemake --use-conda`, Snakemake creates them itself.
4. Put the raw reads in `data/raw/` (see `workflow/scripts/01-data/README.md`).
5. Run the workflow from the repository root: `snakemake --cores 4 all`.

Stages 05 and 07 also need the clinical table, which is not public (see `data/README.md`).

### Software

STAR 2.7.11b, Trim Galore 0.6.11, FastQC 0.12.1, MultiQC 1.33, samtools 1.23.1, Subread/featureCounts 2.1.1, R 4.4.3 with DESeq2 1.46.0, and Python 3.11 with pandas, NumPy, SciPy and Matplotlib. Exact versions are in `envs/`.

### Data

- **Raw reads:** GEO [GSE351338](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE351338) (BioProject PRJNA1545874), public once the article is published. See `data/README.md`.
- **Clinical variables** (age, sex, body mass index, blood gases, spirometry, hypoxemia grade) are **not public**. They are available from the corresponding author on reasonable request and with the approval of the INER research ethics committee. Stages that need them stop with a clear message when the table is absent; the rest of the workflow runs without them.

### Privacy protection

Nothing that identifies a participant or describes a participant clinically can enter this repository. The rules are applied before and after every push:

1. **`.gitignore`** keeps the raw reads, alignments, clinical table and large intermediate results out of git.
2. **Local pre-push guard.** Enable it once per clone: `git config core.hooksPath .githooks`. It refuses other destinations and runs `.github/scripts/check_public_content.py` on every commit being pushed.
3. **GitHub Actions** (`.github/workflows/privacy-check.yml`) runs the same check on every push and pull request, over the whole history. It runs after the push has arrived, so it reports a problem but cannot stop it; the guard in step 2 is what stops it.

GitHub does not allow push rules on public repositories, so the server does not refuse files by itself. A repository rule forbids deleting `main` or rewriting its history.

The check accepts only the paths and file types listed in its allowlist; refuses tables with clinical or personal columns (age, sex, body mass index, blood gases, spirometry, names, record numbers, dates of birth); refuses study keys, e-mail addresses and local paths; and requires `config/samples.tsv` to keep its documented columns. A new kind of file needs the allowlist to be extended first, on purpose.

### Citation

Please cite the article and this repository; `CITATION.cff` lists the authors. The article reference and its DOI will be added here once it is published.

### License

Code: MIT (`LICENSE`). Data and metadata produced here: CC0-1.0 (`LICENSE-data`). Documentation and figures: CC-BY-4.0 (`LICENSE-docs`).

---

## Español

### Qué es

Un panel dirigido de RNA (AmpliSeq for Illumina, con genes relacionados con la hipoxia y genes de referencia) secuenciado en un Illumina MiSeq, en sangre de pacientes con hipoxemia crónica por apnea obstructiva del sueño (AOS), enfermedad pulmonar obstructiva crónica (EPOC) o enfermedad pulmonar intersticial (EPI), con toma antes y un mes después del oxígeno suplementario, y de controles sanos. Las lecturas se alinean con varios alineadores, y el análisis diferencial se informa a lo largo de un multiverso de configuraciones de análisis.

### Página del proyecto

<https://padilla-hipoxia.labbic.com.mx> presenta el estudio para un público amplio: las muestras y el diseño, la calidad de las lecturas, el panel, el alineamiento y la cuantificación, los productos fuera del panel, la expresión diferencial, las limitaciones y un visor de la cobertura de lecturas sobre el panel en cada biblioteca, con los identificadores públicos de este repositorio. Se construye desde el repositorio de trabajo de los autores; las cifras del artículo se reproducen aquí.

### Flujo y etapas

El diagrama y la tabla de etapas de la sección en inglés valen para las dos versiones; los nombres de carpetas y archivos van en inglés.

### Cómo reproducirlo

1. Instala [conda](https://docs.conda.io) y [Snakemake](https://snakemake.readthedocs.io).
2. Clona el repositorio y entra en él.
3. Crea los entornos: `conda env create -f envs/quality-control.yml`, y lo mismo con `alignment.yml`, `alignment-bench.yml`, `analysis-r.yml` y `analysis-py.yml`. Con `snakemake --use-conda`, Snakemake los crea solo.
4. Pon las lecturas crudas en `data/raw/` (ver `workflow/scripts/01-data/README.md`).
5. Corre el flujo desde la raíz del repositorio: `snakemake --cores 4 all`.

Las etapas 05 y 07 necesitan además la tabla clínica, que no es pública (ver `data/README.md`).

### Datos

- **Lecturas crudas:** GEO [GSE351338](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE351338) (BioProject PRJNA1545874), públicas a partir de la publicación del artículo. Ver `data/README.md`.
- **Variables clínicas** (edad, sexo, índice de masa corporal, gases arteriales, espirometría, grado de hipoxemia): **no son públicas**. Se solicitan al autor de correspondencia, con justificación y con la aprobación del comité de ética en investigación del INER. Las etapas que las necesitan se detienen con un mensaje claro si la tabla no está; el resto del flujo corre sin ellas.

### Protección de la privacidad

Nada que identifique a un participante o lo describa clínicamente puede entrar a este repositorio. Las reglas se aplican antes y después de cada push: el `.gitignore` deja fuera de git las lecturas crudas, los alineamientos, la tabla clínica y los resultados intermedios pesados; el candado local revisa cada commit antes de enviarlo (se activa una vez por copia con `git config core.hooksPath .githooks`); y GitHub Actions repite la revisión después de cada push, cuando el archivo ya llegó, así que avisa pero no lo detiene. GitHub no permite reglas de push en repositorios públicos, de modo que el servidor no rechaza archivos por sí mismo; una regla del repositorio impide borrar `main` o reescribir su historia. La revisión solo acepta las rutas y los tipos de archivo de su lista de permitidos; un tipo de archivo nuevo exige ampliar esa lista a propósito.

### Cita y licencia

Cita el artículo y este repositorio; `CITATION.cff` lista a los autores. Código: MIT (`LICENSE`). Datos y metadatos producidos aquí: CC0-1.0 (`LICENSE-data`). Documentación y figuras: CC-BY-4.0 (`LICENSE-docs`).

---

Laboratorio de Biología Computacional (LABBIC) · Instituto Nacional de Enfermedades Respiratorias Ismael Cosío Villegas (INER), Mexico City.
