#!/usr/bin/env python3
"""Turn a featureCounts output into a count matrix with one column per library.

featureCounts names each column after the path of its BAM file and writes the full
command, with local paths, on its first line. This script keeps only the counts,
names the columns by library key, and does the same with the .summary file.

With --genes, the rows are Ensembl genes and the output is split in two tables:
  - <counts.tsv>: the genes the panel was designed for
    (config/panel/panel-genes-ensembl115.tsv). This is the only table the statistics
    of stage 04 read.
  - <off-target.tsv>: every other gene with at least one read pair in any library.
    Reads that leave a target (to a pseudogene, an antisense gene or a neighbouring
    gene) are kept here for a separate, exploratory analysis; they never enter the
    differential analysis of the panel genes.
Each row carries the gene name and biotype from the annotation. Some genes have no
name in Ensembl 115; their name is left empty and they are kept by identifier.

Usage:
  tidy-counts.py <featurecounts.txt> <counts.tsv> <summary.tsv>
                 [--genes <annotation.gtf> <panel-genes.tsv> <off-target.tsv>]
"""
import re
import sys
from pathlib import Path

import pandas as pd


def library(path):
    return Path(path).name.removesuffix(".bam")


def gene_table(gtf):
    """gene_id, gene_name and gene_biotype of every gene line of the GTF."""
    rows = []
    with open(gtf) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.split("\t", 8)
            if len(fields) < 9 or fields[2] != "gene":
                continue
            attributes = dict(re.findall(r'(\S+) "([^"]*)"', fields[8]))
            rows.append({"ensembl_gene_id": attributes["gene_id"],
                         "gene": attributes.get("gene_name", ""),
                         "biotype": attributes.get("gene_biotype", "")})
    return pd.DataFrame(rows)


def main(raw, counts_out, summary_out, *rest):
    table = pd.read_csv(raw, sep="\t", comment="#")
    libraries = [c for c in table.columns if c.endswith(".bam")]
    table = table.rename(columns={c: library(c) for c in libraries})
    names = [library(c) for c in libraries]
    if rest and rest[0] == "--genes":
        annotation, panel = gene_table(rest[1]), pd.read_csv(rest[2], sep="\t")
        missing = set(panel.ensembl_gene_id) - set(table.Geneid)
        if missing:
            sys.exit(f"panel genes missing from the annotation: {sorted(missing)}")
        table = table.rename(columns={"Geneid": "ensembl_gene_id"}).merge(
            annotation, on="ensembl_gene_id", how="left", validate="1:1")
        table = table[["ensembl_gene_id", "gene", "biotype", "Length", *names]]
        target = table.ensembl_gene_id.isin(panel.ensembl_gene_id)
        off = table[~target & (table[names] > 0).any(axis=1)].sort_values("ensembl_gene_id")
        off.rename(columns={"Length": "length"}).to_csv(rest[3], sep="\t", index=False)
        table = table[target].sort_values("gene")
    else:
        table = table.rename(columns={"Geneid": "amplicon"})[["amplicon", "Length", *names]]
    table.rename(columns={"Length": "length"}).to_csv(counts_out, sep="\t", index=False)

    summary = pd.read_csv(raw + ".summary", sep="\t")
    summary = summary.rename(columns={c: library(c) for c in summary.columns if c.endswith(".bam")})
    summary = summary.rename(columns={"Status": "status"})
    summary = summary[(summary[names] != 0).any(axis=1)]
    summary.to_csv(summary_out, sep="\t", index=False)


if __name__ == "__main__":
    main(*sys.argv[1:])
