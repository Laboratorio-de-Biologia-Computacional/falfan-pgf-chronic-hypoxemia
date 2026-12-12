#!/usr/bin/env python3
"""One row per FASTQ file from the FastQC reports, and a summary of the run.

Reads fastqc_data.txt inside each *_fastqc.zip (the primary source; MultiQC is not
needed) and writes:
  - a table with reads, length range, GC content, duplicated reads, the highest
    adapter content, the most overrepresented sequence and the pass/warn/fail
    status of six FastQC modules;
  - a summary with the number of sequencing runs and the shortest and longest reads,
    which the Methods of the article state.

In a targeted amplicon panel, high duplication and overrepresented sequences are
expected, not a defect: every read of an amplicon starts at the same position. What
matters is base quality, adapter content and read length.

Usage:
  fastqc-metrics.py <samples.tsv> <metrics.tsv> <summary.tsv> <fastqc.zip> [...]
"""
import re
import sys
import zipfile
from pathlib import Path

import pandas as pd

MODULES = (("Per base sequence quality", "per_base_quality"),
           ("Per sequence quality scores", "per_sequence_quality"),
           ("Per base sequence content", "per_base_content"),
           ("Adapter Content", "adapter_content"),
           ("Overrepresented sequences", "overrepresented_sequences"),
           ("Sequence Duplication Levels", "duplication_levels"))


def numeric(line):
    """True only for data lines: the Adapter Content block starts with a header line
    whose adapter names would otherwise be read as numbers."""
    return bool(re.match(r"^\d+(-\d+)?$", line.split("\t")[0].strip()))


def metrics(zip_path):
    with zipfile.ZipFile(zip_path) as archive:
        name = next(n for n in archive.namelist() if n.endswith("fastqc_data.txt"))
        text = archive.read(name).decode("utf-8", "replace")
    stem = Path(zip_path).name.replace("_fastqc.zip", "")
    library, read = re.match(r"^(.+)_(R[12])$", stem).groups()
    row = {"file": stem + ".fastq.gz", "library": library, "read": read}
    for key, pattern in (("reads", r"^Total Sequences\s+(\d+)"),
                         ("length", r"^Sequence length\s+(\S+)"),
                         ("gc_percent", r"^%GC\s+(\d+)"),
                         ("dedup", r"^#Total Deduplicated Percentage\s+([\d.]+)")):
        found = re.search(pattern, text, re.M)
        row[key] = found.group(1) if found else None
    row["duplicated_percent"] = round(100 - float(row.pop("dedup")), 2)
    for module, label in MODULES:
        found = re.search(r">>" + re.escape(module) + r"\s+(pass|warn|fail)", text)
        row[label] = found.group(1) if found else None
    block = re.search(r">>Adapter Content\s+\w+\n(.*?)>>END_MODULE", text, re.S)
    values = [sum(float(x) for x in line.split("\t")[1:])
              for line in (block.group(1).split("\n") if block else []) if numeric(line)]
    row["adapter_max_percent"] = round(max(values), 2) if values else None
    block = re.search(r">>Overrepresented sequences\s+\w+\n(.*?)>>END_MODULE", text, re.S)
    percents = []
    for line in (block.group(1).split("\n") if block else []):
        parts = line.split("\t")
        if len(parts) >= 3:
            try:
                percents.append(float(parts[2]))
            except ValueError:
                pass
    row["overrepresented_top_percent"] = round(max(percents), 2) if percents else None
    return row


def main(samples, metrics_out, summary_out, *zips):
    table = pd.DataFrame([metrics(z) for z in zips]).sort_values(["library", "read"])
    table.to_csv(metrics_out, sep="\t", index=False)
    lengths = table.length.str.split("-", expand=True).astype(float)
    runs = pd.read_csv(samples, sep="\t").run.nunique()
    summary = pd.DataFrame([{"files": len(table), "sequencing_runs": runs,
                             "shortest_read": int(lengths.min().min()),
                             "longest_read": int(lengths.max().max()),
                             "files_failing_base_quality": int((table.per_base_quality == "fail").sum()),
                             "adapter_max_percent": table.adapter_max_percent.max()}])
    summary.to_csv(summary_out, sep="\t", index=False)
    print(summary.to_string(index=False))


if __name__ == "__main__":
    main(*sys.argv[1:])
