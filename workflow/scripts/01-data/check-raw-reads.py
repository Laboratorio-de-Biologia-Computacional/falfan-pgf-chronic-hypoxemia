#!/usr/bin/env python3
"""Check the raw reads before anything else reads them.

For every library in config/raw-reads.tsv it checks that both FASTQ files are in the
raw-read folder, that their MD5 checksums equal the ones registered in GEO, that R1
and R2 have the same number of reads, that the sequencing run and flow cell in
the first read header match config/samples.tsv, and that the number of read pairs
equals the one in config/samples.tsv (assay controls have none recorded there). It writes one row per library and
stops with an error if any check fails.

Usage:
  check-raw-reads.py <raw_dir> <raw-reads.tsv> <samples.tsv> <output.tsv> <verify_checksums> [threads]
"""
import gzip
import hashlib
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd


def inspect(path):
    """MD5, number of reads and first header of one gzipped FASTQ."""
    md5 = hashlib.md5()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            md5.update(chunk)
    lines = 0
    with gzip.open(path, "rt") as handle:
        header = handle.readline().strip()
        lines = 1 + sum(1 for _ in handle)
    if lines % 4:
        raise ValueError(f"{path}: {lines} lines, not a multiple of 4")
    return md5.hexdigest(), lines // 4, header


def main(raw_dir, raw_reads, samples, output, verify_checksums="True", threads=4):
    verify = str(verify_checksums).lower() == "true"
    raw_dir = Path(raw_dir)
    files = pd.read_csv(raw_reads, sep="\t")
    missing = [f for f in files.file if not (raw_dir / f).is_file()]
    if missing:
        sys.exit(f"{len(missing)} FASTQ missing from {raw_dir}, e.g. {missing[:3]}")
    with ProcessPoolExecutor(int(threads)) as pool:
        found = list(pool.map(inspect, [raw_dir / f for f in files.file]))
    files["md5_found"], files["reads"], files["header"] = zip(*found)

    rows = []
    for library, pair in files.groupby("library"):
        r1, r2 = pair.set_index("read").loc["R1"], pair.set_index("read").loc["R2"]
        # Illumina header: @instrument:run:flowcell:lane:tile:x:y
        fields = r1.header.lstrip("@").split(" ")[0].split(":")
        rows.append({"library": library,
                     "md5_r1_ok": r1.md5 == r1.md5_found, "md5_r2_ok": r2.md5 == r2.md5_found,
                     "read_pairs": r1.reads, "r1_r2_same_reads": r1.reads == r2.reads,
                     "run": int(fields[1]), "flowcell": fields[2]})
    check = pd.DataFrame(rows)

    design = pd.read_csv(samples, sep="\t").set_index("library")
    check["run_matches_samples"] = check.run.values == design.loc[check.library, "run"].values
    check["flowcell_matches_samples"] = check.flowcell.values == design.loc[check.library, "flowcell"].values
    recorded = design.loc[check.library, "read_pairs"].values
    check["read_pairs_match_samples"] = pd.isna(recorded) | (check.read_pairs.values == recorded)
    check.to_csv(output, sep="\t", index=False)

    flags = (["md5_r1_ok", "md5_r2_ok"] if verify else []) + ["r1_r2_same_reads", "run_matches_samples", "flowcell_matches_samples",
             "read_pairs_match_samples"]
    failed = check.loc[~check[flags].all(axis=1), ["library", *flags]]
    if len(failed):
        sys.exit(f"Raw-read check failed for {len(failed)} libraries:\n{failed.to_string(index=False)}")
    what = "checksums, read pairs" if verify else "read pairs (checksums not compared)"
    print(f"{len(check)} libraries: {what}, runs and flow cells verified")


if __name__ == "__main__":
    main(*sys.argv[1:])
