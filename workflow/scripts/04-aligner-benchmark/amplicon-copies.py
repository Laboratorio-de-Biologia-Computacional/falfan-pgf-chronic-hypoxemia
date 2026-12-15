#!/usr/bin/env python3
"""Other places of the genome that match each amplicon, such as processed pseudogenes.

An aligner can give the reads of an amplicon to a copy of it elsewhere in the genome;
LDHA and its processed pseudogenes are the clearest case in this panel. This script
has two steps around a minimap2 run that reports every alignment of each amplicon:

  fasta  writes the sequence of each amplicon, built from the genome and its exon
         blocks in the panel BED12;
  table  reads the SAM of minimap2 and writes one row per alignment, with its
         identity and the genes of the annotation at that place.

Identity is counted over the aligned bases, with every difference against it:
(M - NM) / M, where NM is the edit distance (mismatches, inserted and deleted bases).

minimap2 runs in splice mode, so the amplicon finds its own gene across the intron as
the primary alignment, and contiguous copies of the spliced sequence (processed
pseudogenes) as secondary ones; -p 0.3 keeps secondary alignments down to 30% of the
primary score.

Usage:
  amplicon-copies.py fasta <genome.fa> <amplicons.bed> <amplicons.fa>
  amplicon-copies.py table <alignments.sam> <annotation.gtf> <output.tsv>
"""
import re
import sys
from collections import defaultdict

COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def read_fai(genome):
    fai = {}
    for line in open(f"{genome}.fai"):
        name, length, offset, bases, width = line.split("\t")[:5]
        fai[name] = (int(length), int(offset), int(bases), int(width))
    return fai


def fetch(handle, fai, chrom, start, end):
    length, offset, bases, width = fai[chrom]
    first = offset + (start // bases) * width + start % bases
    last = offset + ((end - 1) // bases) * width + (end - 1) % bases
    handle.seek(first)
    return handle.read(last - first + 1).replace(b"\n", b"").decode().upper()


def write_fasta(genome, bed, out):
    fai = read_fai(genome)
    with open(genome, "rb") as handle, open(out, "w") as fh:
        for line in open(bed):
            c = line.rstrip("\n").split("\t")
            chrom, start, name, strand = c[0], int(c[1]), c[3], c[5]
            sizes = [int(x) for x in c[10].strip(",").split(",")]
            starts = [int(x) for x in c[11].strip(",").split(",")]
            seq = "".join(fetch(handle, fai, chrom, start + s, start + s + n) for s, n in zip(starts, sizes))
            if strand == "-":
                seq = seq.translate(COMPLEMENT)[::-1]
            fh.write(f">{name}\n{seq}\n")


def genes_by_chrom(gtf):
    genes = defaultdict(list)
    for line in open(gtf):
        if line.startswith("#"):
            continue
        c = line.split("\t", 8)
        if c[2] != "gene":
            continue
        name = re.search(r'gene_name "([^"]+)"', c[8]) or re.search(r'gene_id "([^"]+)"', c[8])
        biotype = re.search(r'gene_biotype "([^"]+)"', c[8])
        genes[c[0]].append((int(c[3]), int(c[4]), name.group(1), biotype.group(1) if biotype else "", c[6]))
    return genes


def write_table(sam, gtf, out):
    genes = genes_by_chrom(gtf)
    rows = []
    for line in open(sam):
        if line.startswith("@"):
            continue
        c = line.rstrip("\n").split("\t")
        flag, chrom, pos, mapq, cigar = int(c[1]), c[2], int(c[3]), c[4], c[5]
        if flag & 4:
            continue
        ops = re.findall(r"(\d+)([MIDNSHP=X])", cigar)
        m = sum(int(n) for n, op in ops if op == "M")
        ref_span = sum(int(n) for n, op in ops if op in "MDN=X")
        nm = int(re.search(r"NM:i:(\d+)", line).group(1))
        identity = 100 * (m - nm) / m
        end = pos + ref_span - 1
        here = [g for g in genes.get(chrom, []) if g[0] <= end and g[1] >= pos]
        rows.append((c[0], "secondary" if flag & 256 else ("supplementary" if flag & 2048 else "primary"),
                     chrom, pos, "-" if flag & 16 else "+", cigar, m, nm, f"{identity:.2f}", mapq,
                     ";".join(f"{g[2]} [{g[3]}, {g[4]}]" for g in here) or "none"))
    rows.sort(key=lambda r: (r[0], r[1] != "primary", -float(r[8])))
    with open(out, "w") as fh:
        fh.write("amplicon\talignment\tchrom\tpos\tstrand\tcigar\taligned_bases\tedit_distance\t"
                 "identity_pct\tmapq\tgenes_at_site\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"{len(rows)} alignments for {len({r[0] for r in rows})} amplicons")


if __name__ == "__main__":
    if sys.argv[1] == "fasta":
        write_fasta(*sys.argv[2:5])
    elif sys.argv[1] == "table":
        write_table(*sys.argv[2:5])
    else:
        sys.exit(__doc__)
