#!/usr/bin/env python3
"""Count the reads of each amplicon directly in the FASTQ files, without aligning them.

The reads of an amplicon panel start at a position fixed by the primers, so the first
15 bases of a read are enough to tell which amplicon it comes from. The script:
  1. builds the sequence of each amplicon from the genome and its exon blocks in the
     BED12 of the panel, and names it as the feature of the SAF that contains it: the
     two ANGPT1 amplicons, which share most of their sequence, are one feature there
     (T00013_T00014_ANGPT1) and one unit here, as in the counts of stage 03;
  2. indexes every 15-mer of every amplicon, in both orientations; a 15-mer shared by
     two amplicons is ambiguous and assigns no read;
  3. assigns each read by its first 15 bases; a read with no exact match is retried
     against the variants at one substitution of the index, and kept only if the
     variant points to a single amplicon.

No aligner, annotation or reference index is involved, so the result is a reference
count against which each aligner is measured (rule recovery_by_aligner).

Read pairs per library and amplicon are estimated as the mean of the reads assigned
from R1 and from R2.

Usage:
  direct-count.py <genome.fa> <amplicons.bed> <amplicons.saf> <counts.tsv> <summary.tsv> <threads> <R1.fastq.gz> [...]
The R2 file of each library is found next to its R1 (_R1. -> _R2.).
"""
import gzip
import sys
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

K = 15
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(COMPLEMENT)[::-1]


def read_fai(genome):
    fai = {}
    for line in open(f"{genome}.fai"):
        name, length, offset, bases, width = line.split("\t")[:5]
        fai[name] = (int(length), int(offset), int(bases), int(width))
    return fai


def fetch(handle, fai, chrom, start, end):
    """Bases [start, end) of chrom, 0-based, from an indexed FASTA."""
    length, offset, bases, width = fai[chrom]
    assert 0 <= start < end <= length, (chrom, start, end)
    first = offset + (start // bases) * width + start % bases
    last = offset + ((end - 1) // bases) * width + (end - 1) % bases
    handle.seek(first)
    return handle.read(last - first + 1).replace(b"\n", b"").decode().upper()


def saf_features(saf):
    features = {line.split("\t")[0] for line in list(open(saf))[1:]}
    return {amplicon_id: f for f in features for amplicon_id in f.split("_")[:-1]}


def amplicon_sequences(genome, bed, feature_of):
    """Feature name -> list of the sequences of its amplicons."""
    fai = read_fai(genome)
    seqs = {}
    with open(genome, "rb") as handle:
        for line in open(bed):
            c = line.rstrip("\n").split("\t")
            chrom, start, name = c[0], int(c[1]), c[3]
            sizes = [int(x) for x in c[10].strip(",").split(",")]
            starts = [int(x) for x in c[11].strip(",").split(",")]
            seq = "".join(fetch(handle, fai, chrom, start + s, start + s + n)
                          for s, n in zip(starts, sizes))
            seqs.setdefault(feature_of[name.split("_")[0]], []).append(seq)
    return seqs


def kmer_index(seqs):
    found = {}
    for name, amplicons in seqs.items():
        for strand in [s for seq in amplicons for s in (seq, revcomp(seq))]:
            for i in range(len(strand) - K + 1):
                found.setdefault(strand[i:i + K], set()).add(name)
    return {k: next(iter(v)) for k, v in found.items() if len(v) == 1}, \
        {k for k, v in found.items() if len(v) > 1}


def one_error(index, ambiguous):
    variants = {}
    for kmer, name in index.items():
        for i in range(K):
            for b in "ACGT":
                if b == kmer[i]:
                    continue
                v = kmer[:i] + b + kmer[i + 1:]
                if v in index or v in ambiguous:
                    continue
                variants[v] = name if variants.get(v, name) == name else None
    return {k: v for k, v in variants.items() if v is not None}


INDEX, VARIANTS = {}, {}


def init(index, variants):
    global INDEX, VARIANTS
    INDEX, VARIANTS = index, variants


def count_file(path):
    total, exact, rescued = 0, Counter(), Counter()
    with gzip.open(path, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 != 1:
                continue
            total += 1
            prefix = line[:K]
            name = INDEX.get(prefix)
            if name is not None:
                exact[name] += 1
            elif (name := VARIANTS.get(prefix)) is not None:
                rescued[name] += 1
    return str(path), total, exact, rescued


def main():
    genome, bed, saf, out_counts, out_summary, threads = sys.argv[1:7]
    r1_files = [Path(p) for p in sys.argv[7:]]
    seqs = amplicon_sequences(genome, bed, saf_features(saf))
    index, ambiguous = kmer_index(seqs)
    variants = one_error(index, ambiguous)
    files = []
    for r1 in r1_files:
        r2 = r1.with_name(r1.name.replace("_R1.", "_R2."))
        assert r2.exists() and r2 != r1, r1
        files += [r1, r2]
    with Pool(int(threads), initializer=init, initargs=(index, variants)) as pool:
        results = {p: (t, e, r) for p, t, e, r in pool.imap_unordered(count_file, files)}

    names = list(seqs)
    counts, summary = {}, []
    for r1 in r1_files:
        library = r1.name.split("_R1.")[0]
        mates = []
        for mate in ("R1", "R2"):
            path = str(r1) if mate == "R1" else str(r1.with_name(r1.name.replace("_R1.", "_R2.")))
            total, exact, rescued = results[path]
            assigned = sum(exact.values()) + sum(rescued.values())
            summary.append((library, mate, total, sum(exact.values()), sum(rescued.values()),
                            round(100 * assigned / total, 3)))
            mates.append(exact + rescued)
        counts[library] = [(mates[0][n] + mates[1][n]) / 2 for n in names]

    with open(out_counts, "w") as fh:
        fh.write("amplicon\t" + "\t".join(counts) + "\n")
        for i, n in enumerate(names):
            fh.write(n + "\t" + "\t".join(f"{counts[lib][i]:g}" for lib in counts) + "\n")
    with open(out_summary, "w") as fh:
        fh.write("library\tmate\treads\texact\trescued\tpct_in_panel\n")
        for row in summary:
            fh.write("\t".join(map(str, row)) + "\n")
    pct = [row[5] for row in summary]
    print(f"{len(seqs)} features, {len(index)} unique 15-mers, {len(ambiguous)} ambiguous; "
          f"{len(files)} files, {min(pct)}%-{max(pct)}% of reads in the panel")


if __name__ == "__main__":
    main()
