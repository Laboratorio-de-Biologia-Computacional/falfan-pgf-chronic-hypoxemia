#!/usr/bin/env Rscript
# =============================================================================
# sensitivity.R - the cross-sectional contrasts with covariates added one by one.
#
# The reviewers asked whether the differences hold after adjusting for body-mass
# index and for the share of hemoglobin in each library. Every model is fitted on
# THE SAME samples (those with age, sex and body-mass index), so that the
# difference between two models is the covariate and not the sample:
#
#   M0_reference          ~ run + g
#   M1_age_sex            ~ run + sex + age_z + g
#   M2_bmi                ~ run + bmi_z + g
#   M3_age_sex_bmi        ~ run + sex + age_z + bmi_z + g
#   M4_hbb                ~ run + hbb_z + g
#   M5_all                ~ run + sex + age_z + bmi_z + hbb_z + g
#
# Continuous covariates are standardized within each contrast. The HBB share is
# computed in each aligner, on the column with the technical replicates summed.
# Body-mass index is not a lever of the multiverse (most cases have sleep apnea,
# so adjusting for it partly adjusts for the disease); it is reported here as the
# sensitivity the reviewers asked for.
#
# Configuration: the main one of the multiverse (panel amplicon, genes with any
# read defined on the first aligner, size factors from the panel without HBB,
# technical replicates summed). padj is Benjamini-Hochberg within the contrast.
#
# Inputs:  results/counts/<aligner>/amplicons.tsv (stage 03)
#          config/samples.tsv
#          the clinical table (data/README.md), with a bmi column
# Outputs: <detail>   one row per gene x contrast x model x aligner (not versioned)
#          <summary>  one row per gene x contrast x model: median log2 fold change
#                     and adjusted p-value across aligners, and in how many
#                     aligners it is significant
#
# Usage: sensitivity.R --counts DIR --samples FILE --clinical FILE
#                      --detail FILE --summary FILE [--cores N]
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  i <- match(name, args); if (is.na(i)) default else args[i + 1]
}
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
source(file.path(here, "contrasts.R"))

COUNTS   <- opt("--counts", "results/counts")
SAMPLES  <- opt("--samples", "config/samples.tsv")
CLINICAL <- opt("--clinical", "data/clinical/covariates.tsv")
DETAIL   <- opt("--detail", "results/differential/sensitivity-by-model.csv.gz")
SUMMARY  <- opt("--summary", "results/tables/sensitivity-summary.tsv")
CORES    <- as.integer(opt("--cores", 1))
EXCLUDED <- c("bowtie2")
CONTRASTS <- c("AFTER_vs_CONTROL", "BEFORE_vs_CONTROL", "OSA_baseline_vs_CONTROL",
               "COPD_baseline_vs_CONTROL", "ILD_baseline_vs_CONTROL")
MODELS <- list(
  M0_reference   = ~ run + g,
  M1_age_sex     = ~ run + sex + age_z + g,
  M2_bmi         = ~ run + bmi_z + g,
  M3_age_sex_bmi = ~ run + sex + age_z + bmi_z + g,
  M4_hbb         = ~ run + hbb_z + g,
  M5_all         = ~ run + sex + age_z + bmi_z + hbb_z + g)

if (!file.exists(CLINICAL))
  stop(sprintf("the clinical table is not at %s; see data/README.md", CLINICAL), call. = FALSE)
suppressPackageStartupMessages(library(DESeq2))

D <- study_design(SAMPLES, clinical = CLINICAL, convention = "summed")
d <- D$d
if (!"bmi" %in% names(d)) stop(sprintf("%s has no bmi column", CLINICAL), call. = FALSE)
CS <- design_contrasts(d, D$split_pairs, with_demographics = FALSE)[CONTRASTS]
stopifnot(!any(sapply(CS, is.null)))

aligners <- setdiff(Filter(function(a) file.exists(file.path(COUNTS, a, "amplicons.tsv")),
                           list.dirs(COUNTS, recursive = FALSE, full.names = FALSE)), EXCLUDED)
cat("aligners:", paste(aligners, collapse = ", "), "\n")

read_counts <- function(a) {
  m <- read.delim(file.path(COUNTS, a, "amplicons.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
  genes <- sub("^T[0-9]+_(T[0-9]+_)?", "", m$amplicon)
  libs <- names(D$sum_map)
  m <- as.matrix(m[, libs, drop = FALSE]); rownames(m) <- genes
  m <- t(rowsum(t(m), D$sum_map[libs]))
  m[, d$library, drop = FALSE]
}
ref <- read_counts(aligners[1])
UNIVERSE <- rownames(ref)[rowSums(ref) > 0]

fit <- function(m, col, form, norm_genes, contrast) {
  mm <- tryCatch(model.matrix(form, col), error = function(e) NULL)
  if (is.null(mm) || qr(mm)$rank != ncol(mm)) return(NULL)
  dds <- DESeqDataSetFromMatrix(round(m), colData = col, design = form)
  dds <- estimateSizeFactors(dds, controlGenes = which(rownames(dds) %in% norm_genes))
  dds <- tryCatch(DESeq(dds, quiet = TRUE, fitType = "local"), error = function(e) NULL)
  if (is.null(dds)) return(NULL)
  r <- as.data.frame(results(dds, contrast = contrast))
  r$gene <- rownames(r); r
}
z <- function(x) as.numeric(scale(x))

one_aligner <- function(a) {
  m <- read_counts(a)
  m <- m[intersect(UNIVERSE, rownames(m)), , drop = FALSE]
  norm_genes <- setdiff(rownames(m), "HBB")
  hbb <- m["HBB", ] / colSums(m)
  out <- list()
  for (lab in CONTRASTS) {
    x <- CS[[lab]]
    s <- x$col
    s$hbb <- unname(hbb[s$library])
    s <- s[!is.na(s$bmi) & !is.na(s$age) & !is.na(s$sex), ]
    s$run <- droplevels(factor(s$run)); s$sex <- droplevels(factor(s$sex))
    s$age_z <- z(s$age); s$bmi_z <- z(s$bmi); s$hbb_z <- z(s$hbb)
    contrast <- x$ajustes[[1]]$contraste
    for (mod in names(MODELS)) {
      f <- MODELS[[mod]]
      if (nlevels(s$run) < 2) f <- update(f, ~ . - run)
      r <- fit(m[, s$library, drop = FALSE], s, f, norm_genes, contrast)
      if (is.null(r)) { cat("not of full rank:", a, lab, mod, "\n"); next }
      r$aligner <- a; r$contrast <- lab; r$model <- mod
      r$formula <- paste(deparse(f), collapse = "")
      r$n <- nrow(s); r$n_case <- sum(s$g == contrast[2]); r$n_control <- sum(s$g == contrast[3])
      out[[length(out) + 1]] <- r
    }
  }
  cat("done:", a, "\n")
  do.call(rbind, out)
}

apply_aligners <- if (CORES > 1) function(x, f) parallel::mclapply(x, f, mc.cores = CORES) else lapply
parts <- apply_aligners(aligners, function(a) suppressWarnings(one_aligner(a)))
if (!all(sapply(parts, is.data.frame))) stop("an aligner failed", call. = FALSE)
R <- do.call(rbind, parts); rownames(R) <- NULL
R$significant <- !is.na(R$padj) & R$padj < 0.05
dir.create(dirname(DETAIL), showWarnings = FALSE, recursive = TRUE)
write.csv(R, gzfile(DETAIL), row.names = FALSE)

key <- paste(R$contrast, R$gene, R$model, sep = "|")
S <- do.call(rbind, lapply(split(R, key), function(x) data.frame(
  contrast = x$contrast[1], gene = x$gene[1], model = x$model[1], formula = x$formula[1],
  n = x$n[1], n_case = x$n_case[1], n_control = x$n_control[1], aligners = nrow(x),
  significant_in = sum(x$significant),
  log2fc_median = round(median(x$log2FoldChange, na.rm = TRUE), 3),
  pvalue_median = signif(median(x$pvalue, na.rm = TRUE), 4),
  padj_median = signif(median(x$padj, na.rm = TRUE), 4),
  padj_min = signif(min(x$padj, na.rm = TRUE), 4),
  padj_max = signif(max(x$padj, na.rm = TRUE), 4), stringsAsFactors = FALSE)))
S <- S[order(S$contrast, S$gene, S$model), ]
dir.create(dirname(SUMMARY), showWarnings = FALSE, recursive = TRUE)
write.table(S, SUMMARY, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
print(S[S$gene == "PGF", c("contrast", "model", "n", "significant_in", "log2fc_median", "padj_median")],
      row.names = FALSE)
