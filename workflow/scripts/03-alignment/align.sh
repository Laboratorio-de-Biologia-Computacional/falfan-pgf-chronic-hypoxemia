#!/usr/bin/env bash
# Align one library with one aligner against the whole GRCh38 genome, then sort and
# index the BAM. The reads are not trimmed.
#
# Why the whole genome and not the 33 amplicons: a reference restricted to the
# amplicons forces every read onto the most similar target and hides off-target
# reads by construction. Against the whole genome a read can go to a pseudogene,
# which is the question the panel raises for LDHA, HBB and their pseudogenes.
#
# Usage: align.sh <aligner> <R1.fastq.gz> <R2.fastq.gz> <out.bam> <threads> <index> <genome.fa> <bbmap_memory>
#
# Notes from running the ten aligners on this panel:
# - segemehl writes its split-read file (*.mult.bed) in the working directory, named
#   after the FASTQ; it is run from a temporary folder so the file does not land in
#   the repository. Its peak memory is about 60 GB.
# - BBMap keeps the full FASTA header line as the sequence name, which featureCounts
#   rejects ("the BAM file seems incomplete"); the header is cut to the first word.
# - GSNAP 2024-11-20 occasionally stops with SIGSEGV on a loaded machine; the same
#   library aligns when rerun, so the rule can simply be rerun.
set -euo pipefail

aligner=$1 r1=$2 r2=$3 out=$4 threads=$5 index=$6 genome=$7 bbmap_memory=${8:-24g}
tmp=$(mktemp -d "${out%.bam}.tmp.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
unsorted=$tmp/unsorted.bam

case $aligner in
  star)
    STAR --genomeDir "$index" --readFilesIn "$r1" "$r2" --readFilesCommand zcat \
         --runThreadN "$threads" --outSAMtype BAM Unsorted --outFileNamePrefix "$tmp/" >/dev/null
    mv "$tmp/Aligned.out.bam" "$unsorted" ;;
  hisat2)
    hisat2 -x "$index" -1 "$r1" -2 "$r2" -p "$threads" | samtools view -b -o "$unsorted" - ;;
  bowtie2)
    bowtie2 -x "$index" -1 "$r1" -2 "$r2" -p "$threads" | samtools view -b -o "$unsorted" - ;;
  bwa)
    bwa mem -t "$threads" "$index" "$r1" "$r2" | samtools view -b -o "$unsorted" - ;;
  minimap2)
    minimap2 -ax sr -t "$threads" "$genome" "$r1" "$r2" | samtools view -b -o "$unsorted" - ;;
  subjunc)
    # subjunc writes BAM by default; it has no --BAMoutput option
    subjunc -i "$index" -r "$r1" -R "$r2" -o "$unsorted" -T "$threads" >/dev/null ;;
  segemehl)
    r1=$(realpath "$r1"); r2=$(realpath "$r2"); index=$(realpath "$index"); genome=$(realpath "$genome")
    ( cd "$tmp" && segemehl.x -i "$index" -d "$genome" -q "$r1" -p "$r2" -S -t "$threads" ) \
      | samtools view -b -o "$unsorted" - ;;
  gsnap)
    gsnap -D "$(dirname "$index")" -d "$(basename "$index")" -t "$threads" -N 1 -A sam \
          --gunzip "$r1" "$r2" | samtools view -b -o "$unsorted" - ;;
  magicblast)
    magicblast -db "$index" -query "$r1" -query_mate "$r2" -infmt fastq -paired \
               -num_threads "$threads" -no_unaligned | samtools view -b -o "$unsorted" - ;;
  bbmap)
    bbmap.sh in="$r1" in2="$r2" path="$index" out="$tmp/raw.bam" maxindel=200000 intronlen=20 \
             threads="$threads" -Xmx"$bbmap_memory" overwrite=t
    samtools view -H "$tmp/raw.bam" | sed -E 's/(SN:[^ \t]+)[^\t]*/\1/' > "$tmp/header.sam"
    samtools reheader "$tmp/header.sam" "$tmp/raw.bam" > "$unsorted" ;;
  *)
    echo "unknown aligner: $aligner" >&2; exit 2 ;;
esac

samtools sort -@ 4 -T "$tmp/sort" -o "$out" "$unsorted"
samtools index "$out"
