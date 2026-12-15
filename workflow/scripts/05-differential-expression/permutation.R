#!/usr/bin/env Rscript
# =============================================================================
# permutation.R - p-values of the main configuration that do not rest on the
# negative binomial model.
#
# The Wald p-values of DESeq2 assume the negative binomial model is right. Here
# the same statistic is compared with its own distribution in these data: the
# labels are permuted many times, respecting the design, the model is refitted in
# every aligner, and the observed statistic is placed among the permuted ones.
#
#   cross-sectional contrasts   labels shuffled within each sequencing run, so the
#                               run effect stays as in the real data
#   both time points pooled     labels shuffled between patients (one column each)
#   paired                      before and after exchanged within each patient
#
# Statistic of a gene: the absolute value of the median Wald statistic across
# aligners. Permutation p-value: (1 + b) / (B + 1), b the permutations with a
# statistic at least as large as the observed one. Adjusted across the genes of
# the contrast with Benjamini-Hochberg and, for the family-wise error rate, with
# the single-step maxT of Westfall and Young (the maximum over genes of each
# permutation is the null of every gene).
#
# Configuration: the main one of the multiverse (panel amplicon, genes with any
# read, size factors from the panel without HBB, ~ run + g, ~ person + time when
# paired, replicates summed, every aligner but bowtie2). Seeds: the observed fit
# uses seed 1 and permutation i seed 1000 + i, plus the position of the contrast,
# so that each permutation is the same whatever the number of cores.
#
# Inputs:  results/counts/<aligner>/amplicons.tsv (stage 03), config/samples.tsv
# Outputs: <detail>   one row per permutation (0 = observed), contrast, aligner and
#                     gene (not versioned: about 50 MB)
#          <summary>  one row per contrast and gene: Wald and permutation p-values
#
# Usage: permutation.R --counts DIR --samples FILE --detail FILE --summary FILE
#                      [--permutations 2000] [--cores N] [--summary-only]
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  i <- match(name, args); if (is.na(i)) default else args[i + 1]
}
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
source(file.path(here, "contrasts.R"))

COUNTS  <- opt("--counts", "results/counts")
SAMPLES <- opt("--samples", "config/samples.tsv")
DETAIL  <- opt("--detail", "results/differential/permutation-by-aligner.csv.gz")
SUMMARY <- opt("--summary", "results/tables/permutation-summary.tsv")
B       <- as.integer(opt("--permutations", 2000))
CORES   <- as.integer(opt("--cores", 1))
SUMMARY_ONLY <- "--summary-only" %in% args
EXCLUDED <- c("bowtie2")
# the contrasts the article reports permutation p-values for, in the order of
# design_contrasts (the order fixes the seeds)
CONTRASTS <- c("paired_AFTER_vs_BEFORE", "AFTER_vs_CONTROL", "OSA_baseline_vs_CONTROL",
               "OSA_followup_vs_CONTROL", "OSA_both_times_vs_CONTROL")

if (SUMMARY_ONLY) {
  R <- read.csv(DETAIL, stringsAsFactors = FALSE)
} else {
  suppressPackageStartupMessages(library(DESeq2))
  D  <- study_design(SAMPLES, clinical = NULL, convention = "summed")
  d  <- D$d
  CS <- design_contrasts(d, D$split_pairs, with_demographics = FALSE)
  CS <- CS[intersect(names(CS), CONTRASTS)]
  stopifnot(identical(names(CS), CONTRASTS))

  aligners <- setdiff(Filter(function(a) file.exists(file.path(COUNTS, a, "amplicons.tsv")),
                             list.dirs(COUNTS, recursive = FALSE, full.names = FALSE)), EXCLUDED)
  read_counts <- function(a) {
    m <- read.delim(file.path(COUNTS, a, "amplicons.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
    genes <- sub("^T[0-9]+_(T[0-9]+_)?", "", m$amplicon)
    libs <- names(D$sum_map)
    m <- as.matrix(m[, libs, drop = FALSE]); rownames(m) <- genes
    m <- t(rowsum(t(m), D$sum_map[libs]))
    m[, d$library, drop = FALSE]
  }
  CNT <- setNames(lapply(aligners, read_counts), aligners)
  UNIVERSE <- rownames(CNT[[1]])[rowSums(CNT[[1]]) > 0]
  CNT <- lapply(CNT, function(m) m[intersect(UNIVERSE, rownames(m)), , drop = FALSE])
  cat(sprintf("%d contrasts, %d aligners, %d genes, %d permutations\n",
              length(CS), length(aligners), length(UNIVERSE), B))

  first_form <- function(col, forms) {
    for (a in forms) {
      mm <- tryCatch(model.matrix(a$full_formula, col), error = function(e) NULL)
      if (!is.null(mm) && qr(mm)$rank == ncol(mm) && nrow(col) - ncol(mm) >= 1) return(a)
    }
    NULL
  }
  fit <- function(m, col, forms, norm_genes) {
    a <- first_form(col, forms); if (is.null(a)) return(NULL)
    dds <- DESeqDataSetFromMatrix(round(m), colData = col, design = a$full_formula)
    dds <- estimateSizeFactors(dds, controlGenes = which(rownames(dds) %in% norm_genes))
    dds <- tryCatch(DESeq(dds, quiet = TRUE, fitType = "local"), error = function(e) NULL)
    if (is.null(dds)) return(NULL)
    r <- as.data.frame(results(dds, contrast = a$contrast))
    data.frame(gene = rownames(r), log2FoldChange = r$log2FoldChange, stat = r$stat,
               pvalue = r$pvalue, padj = p.adjust(r$pvalue, "BH"))
  }
  # labels permuted within the structure of the design
  permute <- function(x) {
    col <- x$col
    if (x$group_var == "time") {                      # paired: exchange within patient
      flip <- setNames(runif(length(unique(col$person))) < 0.5, unique(as.character(col$person)))
      f <- flip[as.character(col$person)]
      t0 <- as.character(col$time)
      col$time <- factor(ifelse(f, ifelse(t0 == "AFTER", "BEFORE", "AFTER"), t0),
                         levels = c("BEFORE", "AFTER"))
    } else if (!is.null(x$collapse_by)) {         # between patients
      p <- unique(as.character(col$person))
      lab <- as.character(col$g)[match(p, col$person)]
      lab <- setNames(sample(lab), p)
      col$g <- factor(lab[as.character(col$person)], levels = levels(col$g))
    } else {                                       # within run
      g <- as.character(col$g)
      for (r in unique(col$run)) { i <- which(col$run == r); g[i] <- g[i][sample.int(length(i))] }
      col$g <- factor(g, levels = levels(col$g))
    }
    col
  }
  prep <- function(m, col, x) {
    col$run <- droplevels(factor(col$run))
    if (!is.null(col$person)) col$person <- droplevels(factor(col$person))
    mm <- m[, col$library, drop = FALSE]
    if (!is.null(x$collapse_by)) {
      k <- as.character(col[[x$collapse_by]])
      mm <- t(rowsum(t(mm), k))
      col <- col[!duplicated(k), ]
      col <- col[match(colnames(mm), as.character(col[[x$collapse_by]])), ]
      rownames(col) <- NULL
    }
    list(m = mm, col = col)
  }
  one <- function(i) {
    out <- list()
    for (lab in names(CS)) {
      x <- CS[[lab]]
      set.seed((if (i == 0) 1L else 1000L + i) + match(lab, names(CS)))
      col <- if (i == 0) x$col else permute(x)
      for (a in names(CNT)) {
        p <- prep(CNT[[a]], col, x)
        r <- fit(p$m, p$col, x$fits, setdiff(rownames(CNT[[a]]), "HBB"))
        if (is.null(r)) next
        r$contrast <- lab; r$aligner <- a; r$permutation <- i
        out[[length(out) + 1]] <- r
      }
    }
    do.call(rbind, out)
  }
  run <- if (CORES > 1) function(x, f) parallel::mclapply(x, f, mc.cores = CORES, mc.preschedule = FALSE) else lapply
  parts <- run(0:B, function(i) suppressWarnings(suppressMessages(one(i))))
  bad <- which(!sapply(parts, is.data.frame))
  if (length(bad)) stop(sprintf("%d permutations failed", length(bad)), call. = FALSE)
  R <- do.call(rbind, parts); rownames(R) <- NULL
  dir.create(dirname(DETAIL), showWarnings = FALSE, recursive = TRUE)
  write.csv(R, gzfile(DETAIL), row.names = FALSE)
}

# ---- summary --------------------------------------------------------------------
R$significant <- !is.na(R$padj) & R$padj < 0.05
A <- do.call(rbind, lapply(split(R, list(R$contrast, R$permutation), drop = TRUE), function(x) {
  s <- tapply(x$stat, x$gene, median, na.rm = TRUE)
  data.frame(contrast = x$contrast[1], permutation = x$permutation[1], gene = names(s),
             s = abs(as.numeric(s)), stringsAsFactors = FALSE)
}))
S <- do.call(rbind, lapply(split(A, A$contrast), function(a) {
  o <- a[a$permutation == 0, ]; o <- setNames(o$s, o$gene)
  n <- a[a$permutation > 0, ]
  N <- tapply(n$s, list(n$permutation, n$gene), identity)[, names(o), drop = FALSE]
  nb <- nrow(N)
  p_perm <- sapply(names(o), function(g) (1 + sum(N[, g] >= o[g], na.rm = TRUE)) / (nb + 1))
  mx <- apply(N, 1, max, na.rm = TRUE)
  maxT <- sapply(names(o), function(g) (1 + sum(mx >= o[g])) / (nb + 1))
  w <- R[R$permutation == 0 & R$contrast == a$contrast[1], ]
  data.frame(
    contrast = a$contrast[1], gene = names(o), permutations = nb,
    aligners = as.integer(tapply(w$gene, w$gene, length)[names(o)]),
    log2fc_median = round(as.numeric(tapply(w$log2FoldChange, w$gene, median, na.rm = TRUE)[names(o)]), 3),
    abs_median_stat = round(as.numeric(o), 4),
    p_wald_median = signif(as.numeric(tapply(w$pvalue, w$gene, median, na.rm = TRUE)[names(o)]), 4),
    padj_wald_median = signif(as.numeric(tapply(w$padj, w$gene, median, na.rm = TRUE)[names(o)]), 4),
    significant_wald_in = as.integer(tapply(w$significant, w$gene, sum)[names(o)]),
    p_perm = signif(p_perm, 4), bh_perm = signif(p.adjust(p_perm, "BH"), 4),
    maxT = signif(maxT, 4), stringsAsFactors = FALSE)
}))
S <- S[order(S$contrast, S$p_perm, S$gene), ]
dir.create(dirname(SUMMARY), showWarnings = FALSE, recursive = TRUE)
write.table(S, SUMMARY, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
print(S[S$gene %in% c("PGF", "PDGFB"), c("contrast", "gene", "p_wald_median", "p_perm", "bh_perm", "maxT")],
      row.names = FALSE)
