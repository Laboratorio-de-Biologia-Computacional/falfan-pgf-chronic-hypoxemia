#!/usr/bin/env Rscript
# =============================================================================
# multiverse.R - differential expression of the panel in every analysis
# configuration, not in a chosen one.
#
# Each processing choice moves the adjusted p-value, and with about thirty genes
# several claims cross 0.05 depending on the configuration. The whole grid is
# fitted, and a claim is called robust only if it holds in (almost) all of it.
#
# Levers of the grid (the "multiverse"):
#   unit           the panel amplicon against the Ensembl gene counted with -M -O;
#                  both reduced to the gene, so that the same set is measured two ways
#   universe       Benjamini-Hochberg spreads over all tests: genes with any read,
#                  or genes with >= MIN_PAIRS read pairs in half of the libraries
#   normalization  size factors from the panel without HBB (62-66 % of a library),
#                  or from the three reference genes of the panel
#   aligner        every aligner with counts, except bowtie2 (see EXCLUDED)
#   demographics   age and sex in the cross-sectional models, as a check: they are
#                  balanced between cases and controls; not in the paired models,
#                  where they are constant within patient
# Body-mass index is not a lever on purpose: it is part of the case definition
# (most cases have sleep apnea), so adjusting for it adjusts for the disease.
#
# The technical replicates (two libraries of the same patient and time) are not
# a lever: they are summed, which is their maximum-likelihood combination. The
# other three conventions are run as declared sensitivity, outside the verdict.
#
# Inputs:  results/counts/<aligner>/amplicons.tsv and panel-genes.tsv (stage 03)
#          config/samples.tsv
#          the clinical table: one row per library with sex, age and
#            hypoxemia_grade. Not public; requested from the corresponding author.
# Outputs: <outdir>/multiverse-grid.csv.gz   one row per gene x contrast x
#            configuration (not versioned: about 20 MB)
#          <outdir>/multiverse-claims.tsv    one row per gene x contrast: the
#            verdict, the lever that decides it and the main configuration
#
# Usage: multiverse.R --counts DIR --samples FILE --clinical FILE --outdir DIR
#                     --claims FILE [--cores N]
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  i <- match(name, args); if (is.na(i)) default else args[i + 1]
}
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE)[1]))
source(file.path(here, "contrasts.R"))

COUNTS   <- opt("--counts", "results/counts")
SAMPLES  <- opt("--samples", "config/samples.tsv")
CLINICAL <- opt("--clinical")
OUTDIR   <- opt("--outdir", "results/differential")
CLAIMS   <- opt("--claims", "results/tables/multiverse-claims.tsv")
CORES    <- as.integer(opt("--cores", 1))

# The article's verdicts include the demographics lever and three contrasts that
# need sex or the hypoxemia grade, so the grid does not run without the table.
if (is.null(CLINICAL) || !nzchar(CLINICAL) || !file.exists(CLINICAL))
  stop(paste0(
    "the clinical table is not available (", if (is.null(CLINICAL)) "no path" else CLINICAL, ").\n",
    "  This stage needs sex, age and hypoxemia grade per library: the verdicts of the\n",
    "  article include age and sex as a lever and three contrasts by sex or grade.\n",
    "  These are clinical data and are not public; they are requested from the\n",
    "  corresponding author (see data/README.md). Put the table at the path given by\n",
    "  `clinical` in config/config.yaml."), call. = FALSE)

suppressPackageStartupMessages(library(DESeq2))

EXCLUDED   <- c("bowtie2")
WHY_EXCL   <- "end-to-end mode recovers about 1 % of the median count per amplicon of the other aligners"
REFERENCE  <- c("POLR2A", "EMC8", "COPS5")
MIN_PAIRS  <- 10
ROBUST_AT  <- 0.75
UNITS      <- c(panel_amplicon = "amplicons", ensembl_gene = "panel-genes")
DEMOGRAPHICS <- c(FALSE, TRUE)
CONVENTIONS  <- c(one_point_deepest = "deepest", one_point_shallowest = "shallowest",
                  replicates_summed = "summed", all_libraries = "all")
MAIN         <- "replicates_summed"

# ---- the claims table: one row per gene x contrast ----------------------------
summarize_grid <- function(G) {
  key <- paste(G$contrast, G$gene)
  agg <- do.call(rbind, lapply(split(G, key), function(x) {
    # the verdict is computed on the main convention only
    v <- x[x$sample_convention == MAIN, ]
    if (!nrow(v)) v <- x
    # the main configuration, declared in advance
    p <- v[v$universe == "wide_any_read" & v$normalization == "panel_without_HBB" &
           v$unit == names(UNITS)[1] & !v$demographics, ]
    lever <- ""
    if (any(v$significant) && !all(v$significant)) {
      levers <- intersect(c("unit", "universe", "normalization", "aligner", "demographics"),
                          names(v)[sapply(v, function(w) length(unique(w)) > 1)])
      rates <- sapply(levers, function(w) diff(range(tapply(v$significant, v[[w]], mean))))
      lever <- if (length(rates)) names(which.max(rates)) else ""
    }
    sens <- sapply(setdiff(names(CONVENTIONS), MAIN), function(k) {
      y <- x[x$sample_convention == k, ]
      if (nrow(y)) round(mean(y$significant), 4) else NA_real_
    })
    f <- mean(v$significant)
    data.frame(
      contrast = x$contrast[1], gene = x$gene[1], main_convention = MAIN,
      n_configurations = nrow(v), n_significant = sum(v$significant),
      fraction_significant = round(f, 4),
      robustness = if (f == 1) "robust in all" else if (f >= ROBUST_AT) "robust"
                   else if (any(v$significant)) "fragile" else "no signal",
      deciding_lever = lever,
      fraction_one_point_deepest = sens[["one_point_deepest"]],
      fraction_one_point_shallowest = sens[["one_point_shallowest"]],
      fraction_all_libraries = sens[["all_libraries"]],
      verdict_changes_with_convention = any(na.omit(c(sens >= ROBUST_AT)) != (f >= ROBUST_AT)),
      log2fc_main = if (!nrow(p) || all(is.na(p$log2FoldChange))) NA_real_
                    else round(median(p$log2FoldChange, na.rm = TRUE), 4),
      padj_main = if (!nrow(p)) NA_real_ else signif(median(p$padj, na.rm = TRUE), 4),
      log2fc_min = if (all(is.na(v$log2FoldChange))) NA_real_ else round(min(v$log2FoldChange, na.rm = TRUE), 4),
      log2fc_max = if (all(is.na(v$log2FoldChange))) NA_real_ else round(max(v$log2FoldChange, na.rm = TRUE), 4),
      same_sign = if (all(is.na(v$log2FoldChange))) NA
                  else length(unique(na.omit(v$log2FoldChange) > 0)) == 1,
      test = x$test[1], unit_of_observation = x$unit_of_observation[1],
      n_patients = x$n_patients[1], test_df = x$test_df[1],
      n_samples = if (nrow(p)) p$n_samples[1] else NA_integer_,
      n_samples_all = max(x$n_samples),
      n_smaller_group = if (nrow(p)) p$n_smaller_group[1] else min(v$n_smaller_group),
      n_smallest_cell = if (nrow(p)) p$n_smallest_cell[1] else min(v$n_smallest_cell),
      aligners = paste(sort(unique(v$aligner)), collapse = ";"),
      n_with_fallback = sum(v$fallback > 0),
      models_used = paste(sort(unique(v$model_used)), collapse = " | "),
      stringsAsFactors = FALSE)
  }))
  agg[order(-agg$fraction_significant, agg$contrast, agg$gene), ]
}

# ---- the design, in every convention ------------------------------------------
DES <- lapply(CONVENTIONS, function(u) study_design(SAMPLES, CLINICAL, convention = u))
for (nm in names(DES))
  cat(sprintf("design %-22s %d samples, %d patients with both times, %d pairs split across runs\n",
              nm, nrow(DES[[nm]]$d), length(DES[[nm]]$with_both), length(DES[[nm]]$split_pairs)))
d_all <- DES[["all_libraries"]]$d

# ---- aligners: those with both counting units, minus the excluded ------------
cand <- list.dirs(COUNTS, recursive = FALSE, full.names = FALSE)
has_all <- function(a) all(file.exists(file.path(COUNTS, a, sprintf("%s.tsv", UNITS))))
aligners <- setdiff(Filter(has_all, cand), EXCLUDED)
cat("aligners:", paste(aligners, collapse = ", "), "\n")
cat("excluded:", paste(EXCLUDED, collapse = ", "), "-", WHY_EXCL, "\n")
stopifnot(length(aligners) >= 2)

# both units come back with the gene as row name
read_unit <- function(a, file) {
  m <- read.delim(file.path(COUNTS, a, sprintf("%s.tsv", file)), check.names = FALSE,
                  stringsAsFactors = FALSE)
  genes <- if (file == "amplicons") sub("^T[0-9]+_(T[0-9]+_)?", "", m$amplicon) else m$gene
  stopifnot(!anyDuplicated(genes))
  missing <- setdiff(d_all$library, colnames(m))
  if (length(missing)) stop(sprintf("%s/%s: %d libraries missing", a, file, length(missing)))
  m <- m[, d_all$library, drop = FALSE]
  rownames(m) <- genes
  m
}
CNT <- lapply(UNITS, function(u) setNames(lapply(aligners, read_unit, file = u), aligners))

# The universes are defined on one unit and aligner and applied to all, so that
# the comparison is of two ways to measure the same genes.
ref <- CNT[[1]][[1]]
universes <- list(
  wide_any_read          = rownames(ref)[rowSums(ref) > 0],
  narrow_declared_filter = rownames(ref)[rowSums(ref >= MIN_PAIRS) >= floor(ncol(ref) / 2)])
cat(sprintf("universes (on %s, %s): %d genes with any read, %d with >= %d pairs in half the libraries\n",
            names(CNT)[1], aligners[1], length(universes[[1]]), length(universes[[2]]), MIN_PAIRS))

# Declared fallback: if the design matrix loses rank the next form is tried, and
# the form used is recorded.
fit <- function(m, col, forms, norm_genes) {
  for (k in seq_along(forms)) {
    a <- forms[[k]]
    mm <- tryCatch(model.matrix(a$full_formula, col), error = function(e) NULL)
    if (is.null(mm) || qr(mm)$rank != ncol(mm)) next
    # a likelihood-ratio test needs a nested reduced model with rank and at
    # least one degree of freedom
    if (!is.null(a$reduced_formula)) {
      mr <- tryCatch(model.matrix(a$reduced_formula, col), error = function(e) NULL)
      if (is.null(mr) || qr(mr)$rank != ncol(mr) || ncol(mm) - ncol(mr) < 1) next
    }
    dds <- DESeqDataSetFromMatrix(round(as.matrix(m)), colData = col, design = a$full_formula)
    idx <- which(rownames(dds) %in% norm_genes)
    if (length(idx) < 3) return(NULL)
    dds <- estimateSizeFactors(dds, controlGenes = idx)
    dds <- tryCatch(
      if (is.null(a$reduced_formula)) DESeq(dds, quiet = TRUE, fitType = "local")
      else DESeq(dds, test = "LRT", reduced = a$reduced_formula, quiet = TRUE, fitType = "local"),
      error = function(e) NULL)
    if (is.null(dds)) next
    r <- as.data.frame(if (is.null(a$contrast)) results(dds) else results(dds, contrast = a$contrast))
    # in a likelihood-ratio test the log2 fold change is that of the last
    # coefficient, not of the question: it is removed rather than misread
    if (!is.null(a$reduced_formula)) {
      r$log2FoldChange <- NA_real_; r$lfcSE <- NA_real_
      r$test_df <- ncol(mm) - ncol(model.matrix(a$reduced_formula, col))
    } else {
      r$test_df <- NA_integer_
    }
    r$test <- if (is.null(a$reduced_formula)) "Wald" else "likelihood ratio"
    r$gene <- rownames(r)
    r$model_used <- paste(deparse(a$full_formula), collapse = "")
    r$fallback <- k - 1L
    return(r)
  }
  NULL
}

# ---- the grid: blocks (unit x aligner) are independent --------------------------
blocks <- expand.grid(unit = names(CNT), aligner = aligners, stringsAsFactors = FALSE)
cat(sprintf("grid: %d blocks (unit x aligner) on %d cores\n", nrow(blocks), CORES))

one_block <- function(i) {
  u <- blocks$unit[i]; a <- blocks$aligner[i]
  m_a <- CNT[[u]][[a]]
  # one matrix per convention: "summed" adds the columns of the two libraries of
  # the same point into the column of the deeper one
  M_c <- lapply(DES, function(D) if (is.null(D$sum_map)) m_a else t(rowsum(t(m_a), D$sum_map[colnames(m_a)])))
  out <- list()
  for (nu in names(universes)) {
    genes <- intersect(universes[[nu]], rownames(m_a))
    norms <- list(panel_without_HBB = setdiff(genes, "HBB"),
                  reference_genes   = intersect(genes, REFERENCE))
    for (nn in names(norms)) {
      for (nc in names(DES)) {
        for (demog in DEMOGRAPHICS) {
          cs <- design_contrasts(DES[[nc]]$d, DES[[nc]]$split_pairs, with_demographics = demog)
          for (lab in names(cs)) {
            s <- cs[[lab]]
            if (demog && !s$uses_demographics) next
            mm <- M_c[[nc]][genes, s$col$library, drop = FALSE]
            cl <- s$col
            # one patient, one column: the counts of the two times are summed
            if (!is.null(s$collapse_by)) {
              k <- cl[[s$collapse_by]]
              mm <- t(rowsum(t(mm), k))
              cl <- cl[!duplicated(k), ]
              cl <- cl[match(colnames(mm), cl[[s$collapse_by]]), ]
              stopifnot(nrow(cl) == ncol(mm))
            }
            r <- fit(mm, cl, s$fits, norms[[nn]])
            if (is.null(r)) next
            r$contrast <- lab; r$aligner <- a; r$unit <- u; r$universe <- nu
            r$normalization <- nn; r$demographics <- demog; r$sample_convention <- nc
            r$n_samples <- nrow(cl); r$n_genes_universe <- length(genes)
            r$unit_of_observation <- s$unit_of_observation
            r$n_patients <- s$n_pacientes
            r$n_smaller_group <- s$n_smaller_group; r$n_smallest_cell <- s$n_smallest_cell
            out[[length(out) + 1]] <- r
          }
        }
      }
    }
  }
  cat("done:", u, a, "\n")
  do.call(rbind, out)
}

# DESeq2 warns once per fit that `post` is numeric, which is what makes the
# interaction estimable; the warnings are silenced here only.
apply_blocks <- if (CORES > 1) function(x, f) parallel::mclapply(x, f, mc.cores = CORES) else lapply
parts <- apply_blocks(seq_len(nrow(blocks)), function(i) suppressWarnings(one_block(i)))
bad <- which(!sapply(parts, is.data.frame))
if (length(bad))
  stop(sprintf("%d blocks failed: %s", length(bad),
               paste(blocks$unit[bad], blocks$aligner[bad], sep = "/", collapse = ", ")), call. = FALSE)
G <- do.call(rbind, parts)
rownames(G) <- NULL
G$significant <- !is.na(G$padj) & G$padj < 0.05

dir.create(OUTDIR, showWarnings = FALSE, recursive = TRUE)
write.csv(G, gzfile(file.path(OUTDIR, "multiverse-grid.csv.gz")), row.names = FALSE)
agg <- summarize_grid(G)
dir.create(dirname(CLAIMS), showWarnings = FALSE, recursive = TRUE)
write.table(agg, CLAIMS, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

cat(sprintf("\ngrid: %d rows | configurations per claim: %s | %d units x %d aligners | DESeq2 %s\n",
            nrow(G), paste(sort(unique(agg$n_configurations)), collapse = " and "),
            length(CNT), length(aligners), as.character(packageVersion("DESeq2"))))
print(table(agg$robustness))
