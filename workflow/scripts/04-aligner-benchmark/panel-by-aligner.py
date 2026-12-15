#!/usr/bin/env python3
"""What each aligner puts on the panel, from the counts of stage 03.

One row per aligner, over all sequenced libraries (assay controls included):
  - read pairs on the panel (amplicon unit, unique assignment) and the share of the
    pairs featureCounts saw that were assigned;
  - the share of the panel that goes to HBB, and to LDHA in each counting unit: LDHA
    is the clearest case of an amplicon whose reads some aligners give to its
    processed pseudogenes;
  - NOS1 and NOS2: read pairs and libraries with at least one pair, the two genes
    that could not be measured;
  - the amplicons that received no read pair at all.

Usage:
  panel-by-aligner.py <counts folder> <output.tsv> <aligner> [<aligner> ...]
"""
import sys
from pathlib import Path

import pandas as pd

NOT_ANALYZED = {"bowtie2"}  # recovers too few reads; left out of stage 05


def libraries(table):
    return [c for c in table.columns if c.startswith("HX-S")]


def row(folder, aligner):
    amp = pd.read_csv(folder / aligner / "amplicons.tsv", sep="\t", index_col="amplicon")
    gen = pd.read_csv(folder / aligner / "panel-genes.tsv", sep="\t", index_col="gene")
    summ = pd.read_csv(folder / aligner / "amplicons-summary.tsv", sep="\t", index_col="status")
    libs = libraries(amp)
    assert libs == libraries(gen) == libraries(summ), aligner
    a, g = amp[libs], gen[libs]
    gene_of = pd.Series(a.index.str.split("_", n=1).str[1], index=a.index)
    total = int(a.values.sum())
    out = {
        "aligner": aligner,
        "used_in_analysis": aligner not in NOT_ANALYZED,
        "libraries": len(libs),
        "panel_read_pairs": total,
        "assigned_pct": round(100 * summ.loc["Assigned"].sum() / summ.values.sum(), 2),
        "hbb_pct_of_panel": round(100 * a[gene_of == "HBB"].values.sum() / total, 2),
        "ldha_pct_of_panel_amplicon": round(100 * a[gene_of == "LDHA"].values.sum() / total, 3),
        "ldha_pct_of_panel_gene": round(100 * g.loc["LDHA"].sum() / g.values.sum(), 3),
    }
    for gene in ("NOS1", "NOS2"):
        pairs = a[gene_of == gene].sum()
        out[f"{gene.lower()}_read_pairs"] = int(pairs.sum())
        out[f"{gene.lower()}_libraries"] = int((pairs > 0).sum())
    empty = a.index[a.sum(axis=1) == 0]
    out["amplicons_without_pairs"] = ",".join(gene_of[empty]) or "none"
    return out


def main():
    folder, output, aligners = Path(sys.argv[1]), Path(sys.argv[2]), sys.argv[3:]
    t = pd.DataFrame([row(folder, a) for a in aligners])
    t = t.sort_values(["used_in_analysis", "panel_read_pairs"], ascending=[False, False])
    t.to_csv(output, sep="\t", index=False)
    used = t[t.used_in_analysis]
    print(f"{len(t)} aligners; in the analysis, LDHA takes "
          f"{used.ldha_pct_of_panel_amplicon.min()}%-{used.ldha_pct_of_panel_amplicon.max()}% "
          f"of the panel (amplicon unit) and "
          f"{used.ldha_pct_of_panel_gene.min()}%-{used.ldha_pct_of_panel_gene.max()}% (gene unit)")


if __name__ == "__main__":
    main()
