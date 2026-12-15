#!/usr/bin/env python3
"""How many of the panel reads each aligner recovers, against the direct count.

For each library, the read pairs an aligner assigns to the panel (amplicon unit,
unique assignment, stage 03) are divided by the read pairs counted directly in the
FASTQ files (direct-count.py). One row per aligner with the mean, median, minimum and
maximum of that ratio over the libraries, and the ratio of the totals.

Usage:
  recovery-by-aligner.py <direct-counts.tsv> <counts folder> <output.tsv> <aligner> [...]
"""
import sys
from pathlib import Path

import pandas as pd


def main():
    direct = pd.read_csv(sys.argv[1], sep="\t", index_col="amplicon").sum()
    folder, output, aligners = Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4:]
    rows = []
    for aligner in aligners:
        amp = pd.read_csv(folder / aligner / "amplicons.tsv", sep="\t", index_col="amplicon")
        pairs = amp[[c for c in amp.columns if c.startswith("HX-S")]].sum()
        assert set(pairs.index) == set(direct.index), aligner
        ratio = pairs / direct[pairs.index]
        rows.append({"aligner": aligner, "libraries": len(ratio),
                     "aligned_pairs": int(pairs.sum()), "direct_pairs": round(direct.sum()),
                     "recovery_mean": round(ratio.mean(), 4), "recovery_median": round(ratio.median(), 4),
                     "recovery_min": round(ratio.min(), 4), "recovery_max": round(ratio.max(), 4),
                     "recovery_of_totals": round(pairs.sum() / direct.sum(), 4)})
    t = pd.DataFrame(rows).sort_values("recovery_mean", ascending=False)
    t.to_csv(output, sep="\t", index=False)
    print(t[["aligner", "recovery_mean", "recovery_of_totals"]].to_string(index=False))


if __name__ == "__main__":
    main()
