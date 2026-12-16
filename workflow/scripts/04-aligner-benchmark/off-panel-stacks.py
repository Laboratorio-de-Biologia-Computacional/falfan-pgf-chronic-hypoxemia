#!/usr/bin/env python3
"""Stacks of reads outside the panel, and the panel primer that may have made each one.

An amplicon leaves a signature in the alignments: many reads that start at the same
base. This script looks for that signature outside the panel, in the BAM files of one
aligner, and describes each stack so it can be told apart from background:

  1. counts, in every library, the primary alignments by their leftmost position,
     leaving out the panel amplicons and 500 bases around them;
  2. groups positions less than 500 bases apart into stacks and keeps those with at
     least <min reads> reads;
  3. for each stack: reads, libraries, reads in the assay controls (which have no
     blood RNA), the most frequent start and the share of reads that start there,
     the median MAPQ, reads chimeric with HBB, the most abundant product of the panel
     (the mate aligned on the HBB amplicon, or a soft-clipped end of 15 bases or more
     that carries a 15-mer of it; not every aligner writes supplementary alignments)
     and the genes there. A junction inside the read with a clip shorter than 15
     bases is not counted: in TENT5C every chimeric read found here has its mate on
     HBB;
  4. looks for the best panel primer within 200 bases of the most frequent start, on
     both strands. A primer can prime off target when its 3' end pairs, so it is
     scored by the bases that match counted from its 3' end until the first mismatch
     (the 3' anchor), and then by all matching bases out of 15.

Primers are the first 15 bases of each amplicon (forward) and the reverse complement of
its last 15 (reverse), from the amplicon sequences of rule amplicon_fasta.

Usage:
  off-panel-stacks.py <bam folder> <samples.tsv> <amplicons.bed> <amplicons.fa> <genome.fa>
                      <annotation.gtf> <min reads> <threads> <output.tsv>
"""
import re
import statistics
import subprocess
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

FLANK = 500        # around the panel amplicons, and the gap that joins two positions
PRIMER_WINDOW = 200
K = 15
COMPLEMENT = str.maketrans("ACGTN", "TGCAN")
PANEL = defaultdict(list)
HBB_KMERS = set()
HBB_SPAN = []


def revcomp(s):
    return s.translate(COMPLEMENT)[::-1]


def in_panel(chrom, pos):
    return any(a <= pos <= b for a, b in PANEL.get(chrom, ()))


def chimeric_with_hbb(cigar, seq):
    ops = re.findall(r"(\d+)([MIDNSHP=X])", cigar)
    clips = []
    if ops and ops[0][1] == "S":
        clips.append(seq[:int(ops[0][0])])
    if ops and ops[-1][1] == "S":
        clips.append(seq[len(seq) - int(ops[-1][0]):])
    return any(clip[i:i + K] in HBB_KMERS for clip in clips if len(clip) >= K
               for i in range(len(clip) - K + 1))


def init(panel, hbb_kmers, hbb_span):
    PANEL.update(panel)
    HBB_KMERS.update(hbb_kmers)
    HBB_SPAN.extend(hbb_span)


def scan(bam):
    """(chrom, pos) -> [reads, MAPQs, reads with a supplementary alignment on HBB]."""
    sites = defaultdict(lambda: [0, [], 0])
    proc = subprocess.Popen(["samtools", "view", "-F", "0x904", str(bam)], stdout=subprocess.PIPE, text=True)
    for line in proc.stdout:
        c = line.rstrip("\n").split("\t")
        chrom, pos = c[2], int(c[3])
        if in_panel(chrom, pos):
            continue
        site = sites[(chrom, pos)]
        site[0] += 1
        site[1].append(int(c[4]))
        mate_chrom = chrom if c[6] == "=" else c[6]
        mate_on_hbb = any(mate_chrom == h[0] and h[1] <= int(c[7]) <= h[2] for h in HBB_SPAN)
        if mate_on_hbb or chimeric_with_hbb(c[5], c[9]):
            site[2] += 1
    assert proc.wait() == 0, bam
    return bam.stem, dict(sites)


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
        genes[c[0]].append((int(c[3]), int(c[4]), f"{name.group(1)} [{biotype.group(1) if biotype else ''}]"))
    return genes


def read_fasta(path):
    seqs, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith(">"):
            name = line[1:]
        elif name:
            seqs[name] = seqs.get(name, "") + line.upper()
    return seqs


def genome_window(genome, chrom, start, end):
    out = subprocess.run(["samtools", "faidx", genome, f"{chrom}:{max(1, start)}-{end}"],
                         capture_output=True, text=True, check=True).stdout
    return "".join(out.split("\n")[1:]).upper()


def best_primer(window, primers):
    """Best (3' anchor, matches, primer, offset of its 5' end from the stack start)."""
    best = (0, 0, "none", 0)
    for strand, seq in (("+", window), ("-", revcomp(window))):
        for i in range(len(seq) - K + 1):
            kmer = seq[i:i + K]
            for name, primer in primers.items():
                anchor = 0
                for x, y in zip(kmer[::-1], primer[::-1]):
                    if x != y:
                        break
                    anchor += 1
                if anchor < best[0]:
                    continue
                matches = sum(x == y for x, y in zip(kmer, primer))
                if (anchor, matches) > best[:2]:
                    offset = i - PRIMER_WINDOW if strand == "+" else len(seq) - i - K - PRIMER_WINDOW
                    best = (anchor, matches, name, offset)
    return best


def main():
    bam_dir, samples, bed, fasta, genome, gtf = sys.argv[1:7]
    min_reads, threads, output = int(sys.argv[7]), int(sys.argv[8]), sys.argv[9]
    for line in open(bed):
        c = line.split("\t")
        PANEL[c[0]].append((int(c[1]) - FLANK, int(c[2]) + FLANK))
        if c[3].endswith("_HBB"):
            HBB_SPAN.append((c[0], int(c[1]) - FLANK, int(c[2]) + FLANK))
    amplicons = read_fasta(fasta)
    for name, seq in amplicons.items():
        if name.endswith("_HBB"):
            for strand in (seq, revcomp(seq)):
                HBB_KMERS.update(strand[i:i + K] for i in range(len(strand) - K + 1))
    header, *rows = [line.rstrip("\n").split("\t") for line in open(samples)]
    controls = {r[0] for r in rows if r[header.index("group")] == "ASSAY_CONTROL"}
    bams = sorted(Path(bam_dir).glob("HX-S*.bam"))
    assert len(bams) == len(rows), (len(bams), len(rows))

    per_library = {}
    with Pool(threads, initializer=init, initargs=(dict(PANEL), set(HBB_KMERS), list(HBB_SPAN))) as pool:
        for library, sites in pool.imap_unordered(scan, bams):
            per_library[library] = sites

    totals = Counter()
    for sites in per_library.values():
        for key, (n, _, _) in sites.items():
            totals[key] += n
    stacks = []
    for (chrom, pos), n in sorted(totals.items()):
        if stacks and stacks[-1]["chrom"] == chrom and pos - stacks[-1]["end"] <= FLANK:
            stacks[-1]["end"] = pos
            stacks[-1]["positions"].append(pos)
        else:
            stacks.append({"chrom": chrom, "start": pos, "end": pos, "positions": [pos]})

    primers = {}
    for name, seq in amplicons.items():
        primers[f"{name}_F"] = seq[:K]
        primers[f"{name}_R"] = revcomp(seq[-K:])
    genes = genes_by_chrom(gtf)

    out = []
    for s in stacks:
        keys = [(s["chrom"], p) for p in s["positions"]]
        reads = sum(totals[k] for k in keys)
        if reads < min_reads:
            continue
        modal = max(keys, key=lambda k: totals[k])
        libs = [lib for lib, sites in per_library.items() if any(k in sites for k in keys)]
        mapq = [q for sites in per_library.values() for k in keys if k in sites for q in sites[k][1]]
        chimeric = sum(sites[k][2] for sites in per_library.values() for k in keys if k in sites)
        in_controls = sum(sites[k][0] for lib, sites in per_library.items() if lib in controls
                          for k in keys if k in sites)
        control_libs = sum(lib in controls for lib in libs)
        here = [g[2] for g in genes.get(s["chrom"], []) if g[0] <= s["end"] and g[1] >= s["start"]]
        window = genome_window(genome, s["chrom"], modal[1] - PRIMER_WINDOW, modal[1] + PRIMER_WINDOW + K - 1)
        anchor, matches, primer, offset = best_primer(window, primers)
        out.append((s["chrom"], s["start"], s["end"], modal[1], reads, len(libs), control_libs, in_controls,
                    round(100 * totals[modal] / reads, 1), statistics.median(mapq), chimeric,
                    primer, anchor, matches, offset, "; ".join(here) or "none"))
    out.sort(key=lambda r: -r[4])
    with open(output, "w") as fh:
        fh.write("chrom\tfirst_start\tlast_start\tmodal_start\treads\tlibraries\tassay_controls_with_reads\treads_in_assay_controls\t"
                 "pct_at_modal_start\tmedian_mapq\treads_chimeric_with_hbb\tbest_primer\tprimer_3p_anchor\t"
                 "primer_matches_of_15\tprimer_offset\tgenes_at_stack\n")
        for r in out:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"{len(out)} stacks with at least {min_reads} reads outside the panel")


if __name__ == "__main__":
    main()
