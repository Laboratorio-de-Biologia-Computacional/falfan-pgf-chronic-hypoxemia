#!/usr/bin/env python3
"""Privacy check of the public repository.

Used by the local pre-push guard (.githooks/pre-push) and by GitHub Actions
(.github/workflows/privacy-check.yml), so both apply the same rules.

A commit fails if any file in it:
  1. is not on the ALLOWLIST of paths and extensions below. Anything unexpected is
     refused, not only what is known to be private;
  2. is larger than 2 MB;
  3. contains participant identifiers (study keys HYP/HIP/HLA), e-mail addresses or
     local paths;
  4. is a table whose header has a clinical or personal column (age, sex, BMI, blood
     gases, spirometry, names, record numbers, dates of birth...);
  5. is config/samples.tsv with columns other than the documented ones.

Every commit is checked, not only the last one: a deleted file still lives in the
history.

Usage:
  check_public_content.py <commit> [<commit> ...]   check those commits
  check_public_content.py --all                     check every commit in the repository
"""
import re
import subprocess
import sys

MAX_BYTES = 2 * 1024 * 1024
MAX_REPORTED = 40

ALLOWLIST = re.compile(r"""^(
      README\.md | CITATION\.cff | LICENSE | LICENSE-data | LICENSE-docs | \.gitignore
    | \.githooks/pre-push
    | \.github/(workflows/[a-z0-9-]+\.ya?ml | scripts/[a-z0-9_]+\.py)
    | config/(README\.md | samples\.tsv | raw-reads\.tsv | immunoassays\.tsv | config\.yaml
              | panel/(panel-GRCh38-[a-z-]+\.(bed|saf) | panel-genes-ensembl115\.tsv))
    | envs/([a-z0-9-]+\.ya?ml | server/[a-z0-9-]+-linux-64\.txt)
    | workflow/(Snakefile | rules/[a-z0-9-]+\.smk
               | scripts/0[1-7]-[a-z-]+/([a-z0-9-]+\.(py|R|sh) | README\.md))
    | data/README\.md
    | results/(README\.md | (counts|tables|figures)/([a-z0-9]+/)?[A-Za-z0-9._-]+\.(tsv|csv|png|pdf|svg|mmd))
    | okf/([a-z0-9/_-]+\.md | tools/(okf_lint\.py | generate_viewer\.py | README\.txt))
)$""", re.X)

IDENTIFIERS = re.compile(
    r"(?<![A-Za-z])(HY?I?P|HLA)[-_ ]?\d{1,3}(?!\d)"   # study keys: HYP, HIP or HLA followed by digits
    r"|(?<![A-Za-z])(HYP|HLA_ID)(?![A-Za-z])"
    r"|/Users/|/home/|/vol/vol1|/opt/conda|[A-Z]:\\Users"
    r"|yibm|labbic-linux"
    r"|[A-Za-z0-9._%+-]+@[A-Za-z0-9.-]+\.[a-z]{2,}")

CLINICAL_COLUMNS = re.compile(
    r"^(age|edad|sex|sexo|gender|genero|bmi|imc|weight|peso|height|talla|"
    r"pao2|paco2|sao2|spo2|hco3|ph|fev1|fvc|fev1_fvc|dlco|"
    r"name|nombre|apellido|surname|expediente|record|mrn|curp|birth|nacimiento|"
    r"date_of_birth|dob|address|direccion|phone|telefono|email|correo|hla_id|id_paciente|patient_id)"
    r"([_ .-].*)?$", re.I)

SAMPLES_HEADER = ["library", "person", "gsm", "group", "diagnosis", "time", "run", "flowcell",
                  "technical_replicate", "read_pairs", "in_differential_design", "patient_has_both_times"]

EXEMPT_FROM_TEXT_SCAN = ("okf/tools/", ".githooks/", ".github/scripts/")  # hold the patterns they look for

# Gene count tables: some HGNC symbols look like study keys (HIP1, HIP2, HP1BP3). In these
# tables the gene column is written by tidy-counts.py from the Ensembl annotation, so it is
# left out of the identifier scan, but only on rows whose first column is an Ensembl gene ID.
GENE_TABLE = re.compile(r"^results/counts/[a-z0-9]+/(panel|off-target)-genes\.tsv$")
ENSEMBL_ROW = re.compile(r"^ENSG\d{11}\t[^\t]*\t")


def git(*args):
    return subprocess.run(["git", *args], capture_output=True, text=True, check=True).stdout


def check_commit(commit):
    problems = []
    for entry in git("ls-tree", "-r", "-l", commit).splitlines():
        meta, path = entry.split("\t", 1)
        _, kind, blob, size = meta.split()
        if kind != "blob":
            continue
        where = f"{commit[:8]} {path}"
        if not ALLOWLIST.match(path):
            problems.append(f"{where}: path not on the allowlist")
        if size != "-" and int(size) > MAX_BYTES:
            problems.append(f"{where}: {int(size) / 1e6:.1f} MB > 2 MB")
            continue
        content = subprocess.run(["git", "cat-file", "-p", blob], capture_output=True).stdout
        if b"\0" in content[:8000]:
            continue  # binary file (figures): checked by path and size only
        text = content.decode("utf-8", "ignore")
        lines = text.splitlines()
        if path.endswith((".tsv", ".csv")) and lines:
            sep = "\t" if path.endswith(".tsv") else ","
            header = [c.strip().strip('"') for c in lines[0].split(sep)]
            clinical = [c for c in header if CLINICAL_COLUMNS.match(c)]
            if clinical:
                problems.append(f"{where}: clinical or personal columns {clinical}")
            if path == "config/samples.tsv" and header != SAMPLES_HEADER:
                problems.append(f"{where}: columns differ from the documented ones {header}")
        if path.startswith(EXEMPT_FROM_TEXT_SCAN):
            continue
        gene_table = bool(GENE_TABLE.match(path))
        for number, line in enumerate(lines, 1):
            if gene_table and ENSEMBL_ROW.match(line):
                gene_id, _, rest = line.split("\t", 2)
                line = f"{gene_id}\t\t{rest}"
            if IDENTIFIERS.search(line):
                problems.append(f"{where}:{number}: {line.strip()[:90]}")
    return problems


def main():
    args = sys.argv[1:]
    commits = git("rev-list", "--all").split() if args == ["--all"] else args
    problems = []
    for commit in commits:
        problems += check_commit(commit)
        if len(problems) >= MAX_REPORTED:
            break
    if problems:
        print("PRIVACY CHECK FAILED\n" + "\n".join(problems[:MAX_REPORTED]), file=sys.stderr)
        sys.exit(1)
    print(f"privacy check passed: {len(commits)} commit(s)")


if __name__ == "__main__":
    main()
