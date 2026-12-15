#!/usr/bin/env Rscript
# =============================================================================
# influence.R - whom each claim depends on: every patient removed in turn.
#
# The multiverse says in how many analysis configurations a claim holds; that is
# robustness to how the data are analysed, not to who is in them. A contrast can
# hold in every configuration and still rest on one patient. Here each patient
# of a contrast is removed, with all of their samples, and the model is fitted
# again in every aligner.
#
# The patient is removed, not the sample: removing one sample of a patient with
# two leaves the other one in, and measures something else.
#
# Configuration: the main one of the multiverse (panel amplicon, wide universe,
# size factors from the panel without HBB, ~ run + group, technical replicates
# summed). The universe is defined on the first aligner and applied to all, as
# in the multiverse, so that Benjamini-Hochberg spreads over the same genes.
# No clinical data are needed: the main configuration has no age or sex.
#
# Inputs:  results/counts/<aligner>/amplicons.tsv (stage 03)
#          config/samples.tsv
# Outputs: <detail>   one row per gene x contrast x patient removed x aligner
#                     (not versioned: about 10 MB)
#          <summary>  one row per gene x contrast: the result with everybody and
#                     the worst case without one patient
#
# The worst case is the patient whose removal leaves the claim significant in the
# fewest aligners and, among those tied there, the one whose removal raises the
# median adjusted p-value the most. Ties are the rule, not the exception (often
# several patients each make a claim fall in every aligner), so the summary also
# counts how many patients reach that minimum: a claim that falls without any one
# of eleven patients does not rest on a single patient. The tie is broken by the
# p-value and not by the order of the patient keys, which carries no meaning.
#
# Usage: influence.R --counts DIR --samples FILE --detail FILE --summary FILE
#                    [--contrasts a,b,c] [--cores N] [--summary-only]
#        --summary-only reads <detail> and writes only <summary>.
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  i <- match(name, args); if (is.na(i)) default else args[i + 1]
}
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
source(file.path(here, "contrasts.R"))

COUNTS    <- opt("--counts", "results/counts")
SAMPLES   <- opt("--samples", "config/samples.tsv")
DETAIL    <- opt("--detail", "results/differential/influence-by-patient.csv.gz")
SUMMARY   <- opt("--summary", "results/tables/influence-summary.tsv")
CORES     <- as.integer(opt("--cores", 1))
SUMMARY_ONLY <- "--summary-only" %in% args
# the contrasts the article reports a leave-one-patient-out for
CONTRASTS <- strsplit(opt("--contrasts", paste(
  "AFTER_vs_CONTROL", "OSA_baseline_vs_CONTROL", "OSA_followup_vs_CONTROL",
  "OSA_both_times_vs_CONTROL", "paired_AFTER_vs_BEFORE", sep = ",")), ",")[[1]]

if (SUMMARY_ONLY) {
  I <- read.csv(DETAIL, stringsAsFactors = FALSE)
} else {
  suppressPackageStartupMessages(library(DESeq2))
  EXCLUDED <- c("bowtie2")   # as in the multiverse

  D <- study_design(SAMPLES, clinical = NULL, convention = "summed")
  d <- D$d
  CS <- design_contrasts(d, D$split_pairs, with_demographics = FALSE)
  missing <- setdiff(CONTRASTS, names(CS))
  if (length(missing)) stop(sprintf("no such contrasts: %s", paste(missing, collapse = ", ")), call. = FALSE)
  cat(sprintf("design: %d samples (replicates summed), %d contrasts\n", nrow(d), length(CONTRASTS)))

  aligners <- setdiff(Filter(function(a) file.exists(file.path(COUNTS, a, "amplicons.tsv")),
                             list.dirs(COUNTS, recursive = FALSE, full.names = FALSE)), EXCLUDED)
  cat("aligners:", paste(aligners, collapse = ", "), "\n")
  stopifnot(length(aligners) >= 2)

  # the amplicon counts reduced to the gene, with the technical replicates summed
  # into the column of the deeper library
  read_counts <- function(a) {
    m <- read.delim(file.path(COUNTS, a, "amplicons.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
    genes <- sub("^T[0-9]+_(T[0-9]+_)?", "", m$amplicon)
    stopifnot(!anyDuplicated(genes))
    libs <- names(D$sum_map)
    absent <- setdiff(libs, colnames(m))
    if (length(absent)) stop(sprintf("%s: %d libraries missing", a, length(absent)), call. = FALSE)
    m <- as.matrix(m[, libs, drop = FALSE]); rownames(m) <- genes
    m <- t(rowsum(t(m), D$sum_map[libs]))
    m[, d$library, drop = FALSE]
  }

  ref <- read_counts(aligners[1])
  UNIVERSE <- rownames(ref)[rowSums(ref) > 0]
  cat(sprintf("universe (on %s): %d genes with any read\n", aligners[1], length(UNIVERSE)))

  fit <- function(m, col, forms, norm_genes) {
    for (a in forms) {
      mm <- tryCatch(model.matrix(a$full_formula, col), error = function(e) NULL)
      if (is.null(mm) || qr(mm)$rank != ncol(mm) || nrow(col) - ncol(mm) < 1) next
      dds <- DESeqDataSetFromMatrix(round(m), colData = col, design = a$full_formula)
      idx <- which(rownames(dds) %in% norm_genes); if (length(idx) < 3) return(NULL)
      dds <- estimateSizeFactors(dds, controlGenes = idx)
      dds <- tryCatch(DESeq(dds, quiet = TRUE, fitType = "local"), error = function(e) NULL)
      if (is.null(dds)) next
      r <- as.data.frame(results(dds, contrast = a$contrast))
      r$gene <- rownames(r); return(r)
    }
    NULL
  }

  one_aligner <- function(a) {
    m <- read_counts(a)
    genes <- intersect(UNIVERSE, rownames(m))
    m <- m[genes, , drop = FALSE]
    norm_genes <- setdiff(genes, "HBB")
    out <- list()
    for (lab in CONTRASTS) {
      x <- CS[[lab]]
      for (who in c("(none)", sort(unique(as.character(x$col$person))))) {
        col <- if (who == "(none)") x$col else x$col[x$col$person != who, ]
        col$run <- droplevels(factor(col$run))
        col$person <- droplevels(factor(col$person))
        if (!is.null(col$g)) col$g <- droplevels(factor(col$g))
        if (!is.null(col$time)) col$time <- factor(col$time, levels = c("BEFORE", "AFTER"))
        # if removing someone leaves one side empty the contrast no longer exists
        if (length(unique(col[[x$group_var]])) < 2) next
        mm <- m[, col$library, drop = FALSE]
        # one patient, one column, when the contrast asks for it
        if (!is.null(x$collapse_by)) {
          k <- col[[x$collapse_by]]
          mm <- t(rowsum(t(mm), as.character(k)))
          col <- col[!duplicated(k), ]
          col <- col[match(colnames(mm), as.character(col[[x$collapse_by]])), ]
          rownames(col) <- NULL
          stopifnot(nrow(col) == ncol(mm))
        }
        r <- fit(mm, col, x$fits, norm_genes)
        if (is.null(r)) next
        r$contrast <- lab; r$aligner <- a; r$patient_removed <- who; r$n_samples <- nrow(col)
        out[[length(out) + 1]] <- r
      }
    }
    cat("done:", a, "\n")
    do.call(rbind, out)
  }

  apply_aligners <- if (CORES > 1) function(x, f) parallel::mclapply(x, f, mc.cores = CORES) else lapply
  parts <- apply_aligners(aligners, function(a) suppressWarnings(one_aligner(a)))
  bad <- which(!sapply(parts, is.data.frame))
  if (length(bad)) stop(sprintf("%d aligners failed: %s", length(bad),
                                paste(aligners[bad], collapse = ", ")), call. = FALSE)
  I <- do.call(rbind, parts)
  rownames(I) <- NULL
  I$significant <- !is.na(I$padj) & I$padj < 0.05
  dir.create(dirname(DETAIL), showWarnings = FALSE, recursive = TRUE)
  write.csv(I, gzfile(DETAIL), row.names = FALSE)
}

# ---- summary: whom each claim depends on --------------------------------------
base <- I[I$patient_removed == "(none)", ]
without <- I[I$patient_removed != "(none)", ]
S <- do.call(rbind, lapply(split(without, paste(without$contrast, without$gene)), function(x) {
  b <- base[base$contrast == x$contrast[1] & base$gene == x$gene[1], ]
  if (!nrow(b)) return(NULL)
  # for each patient removed: in how many aligners the claim stays significant,
  # and its median adjusted p-value across aligners
  per  <- tapply(x$significant, x$patient_removed, sum)
  padj <- tapply(x$padj, x$patient_removed, median, na.rm = TRUE)
  tied <- names(per)[per == min(per)]
  worst <- if (all(is.na(padj[tied]))) tied[1] else tied[which.max(padj[tied])]
  w <- x[x$patient_removed == worst, ]
  data.frame(
    contrast = x$contrast[1], gene = x$gene[1],
    aligners = length(unique(x$aligner)),
    significant_with_all = sum(b$significant),
    padj_with_all = signif(median(b$padj, na.rm = TRUE), 4),
    most_influential_patient = worst,
    significant_without = as.integer(min(per)),
    padj_without = signif(median(w$padj, na.rm = TRUE), 4),
    padj_without_min = signif(min(w$padj, na.rm = TRUE), 4),
    padj_without_max = signif(max(w$padj, na.rm = TRUE), 4),
    log2fc_with_all = round(median(b$log2FoldChange, na.rm = TRUE), 3),
    log2fc_without = round(median(w$log2FoldChange, na.rm = TRUE), 3),
    # how many patients, each removed alone, leave it at that minimum
    patients_at_minimum = length(tied),
    # a claim depends on one patient if it holds with everybody and falls in
    # every aligner when a single patient is removed
    depends_on_one = sum(b$significant) > 0 && min(per) == 0,
    stringsAsFactors = FALSE)
}))
S <- S[order(-S$significant_with_all, S$significant_without, S$contrast, S$gene), ]
dir.create(dirname(SUMMARY), showWarnings = FALSE, recursive = TRUE)
write.table(S, SUMMARY, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

v <- S[S$significant_with_all > 0, ]
cat(sprintf("\n%d fits | %d contrasts x %d genes | claims with signal: %d, of which %d fall without one patient\n",
            nrow(I), length(unique(I$contrast)), length(unique(I$gene)), nrow(v), sum(v$depends_on_one)))
print(v[, c("contrast", "gene", "significant_with_all", "padj_with_all",
            "significant_without", "padj_without", "patients_at_minimum")], row.names = FALSE)
