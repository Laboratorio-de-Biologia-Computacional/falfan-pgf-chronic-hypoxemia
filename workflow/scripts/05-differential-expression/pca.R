#!/usr/bin/env Rscript
# =============================================================================
# pca.R - principal component analysis of the panel, in every aligner.
#
# A PCA is descriptive and needs one system of coordinates, but the claim that
# comes out of it (what structures the samples) is checked like everything else:
# the PCA is repeated in every aligner and pca-associations.py counts in how many
# each association holds. Signs and order of the components are arbitrary in each
# fit, so what is comparable across aligners is the explained variance and the
# association of each variable with each component, not the coordinates.
#
# Samples: the 92 libraries of the differential design, one column each (the
# technical replicates are not summed: the PCA describes libraries). Genes: the
# amplicons reduced to the gene, those with any read. Size factors from the panel
# without HBB, as in the main model; variance-stabilizing transformation with the
# local fit (the parametric one does not fit with thirty genes); PCA centred and
# not scaled.
#
# Each PCA is computed twice: on the transformed matrix as it is (matrix = raw)
# and after removing the effect of the sequencing run (matrix = run_removed), the
# one Figure 1 draws. The run is removed as limma::removeBatchEffect does: every
# gene is fitted against run AND the protected group at once (diagnosis x time
# point: control, COPD before, COPD after, ...) and only the run part is
# subtracted. Fitting against the run alone would take part of the group
# difference with it, since groups are not spread evenly across runs. It can be
# done because every run holds both patients and controls; the script stops if
# run and group are collinear.
#
# Inputs:  results/counts/<aligner>/amplicons.tsv (stage 03), config/samples.tsv
# Outputs: <components>  one row per matrix, aligner and library: PC1-PC4, depth
#                        (read pairs on the panel) and HBB fraction
#          <variance>    explained variance of PC1-PC4 and genes used, per matrix
#                        and aligner
#
# Usage: pca.R --counts DIR --samples FILE --components FILE --variance FILE
# =============================================================================
args <- commandArgs(trailingOnly = TRUE)
opt <- function(name, default = NULL) {
  i <- match(name, args); if (is.na(i)) default else args[i + 1]
}
COUNTS     <- opt("--counts", "results/counts")
SAMPLES    <- opt("--samples", "config/samples.tsv")
COMPONENTS <- opt("--components", "results/tables/pca-components.tsv")
VARIANCE   <- opt("--variance", "results/tables/pca-variance.tsv")
EXCLUDED   <- c("bowtie2")
suppressPackageStartupMessages(library(DESeq2))

h <- read.delim(SAMPLES, stringsAsFactors = FALSE)
d <- h[h$in_differential_design %in% c(TRUE, "True"), ]
aligners <- setdiff(Filter(function(a) file.exists(file.path(COUNTS, a, "amplicons.tsv")),
                           sort(list.dirs(COUNTS, recursive = FALSE, full.names = FALSE))), EXCLUDED)
cat("aligners:", paste(aligners, collapse = ", "), "|", nrow(d), "libraries\n")

remove_run <- function(v, run, protected) {
  lot <- model.matrix(~ factor(run))[, -1, drop = FALSE]
  grp <- model.matrix(~ factor(protected))[, -1, drop = FALSE]
  D <- cbind(1, lot, grp)
  if (qr(D)$rank < ncol(D)) stop("run and group are collinear: the run cannot be separated", call. = FALSE)
  beta <- qr.coef(qr(D), t(v))                       # coefficients x genes
  t(t(v) - lot %*% beta[1 + seq_len(ncol(lot)), , drop = FALSE])
}
pca_of <- function(v) {
  p <- prcomp(t(v), center = TRUE, scale. = FALSE)
  list(x = p$x[, 1:4], var = 100 * p$sdev^2 / sum(p$sdev^2))
}
protected <- paste(d$diagnosis, d$time, sep = "_")
stopifnot(all(table(protected) >= 2))

comp <- list(); vars <- list()
for (a in aligners) {
  m <- read.delim(file.path(COUNTS, a, "amplicons.tsv"), check.names = FALSE, stringsAsFactors = FALSE)
  cts <- as.matrix(m[, d$library, drop = FALSE])
  rownames(cts) <- sub("^T[0-9]+_(T[0-9]+_)?", "", m$amplicon)
  cts <- rowsum(cts, rownames(cts))
  cts <- cts[rowSums(cts) > 0, , drop = FALSE]
  depth <- colSums(cts)
  hbb <- cts["HBB", ] / depth
  dds <- DESeqDataSetFromMatrix(cts, data.frame(row.names = d$library,
                                g = relevel(factor(d$group), "CONTROL")), ~ g)
  sizeFactors(dds) <- estimateSizeFactorsForMatrix(counts(dds)[rownames(cts) != "HBB", , drop = FALSE])
  v <- assay(varianceStabilizingTransformation(dds, blind = TRUE, fitType = "local"))
  for (mx in c("raw", "run_removed")) {
    p <- pca_of(if (mx == "raw") v else remove_run(v, d$run, protected))
    comp[[paste(mx, a)]] <- data.frame(matrix = mx, aligner = a, library = d$library,
                                       round(p$x, 5), depth = depth,
                                       hbb_fraction = round(hbb, 5), row.names = NULL)
    vars[[paste(mx, a)]] <- data.frame(matrix = mx, aligner = a, pc = paste0("PC", 1:4),
                                       variance_pct = round(p$var[1:4], 3), genes = nrow(cts))
    cat(sprintf("  %-11s %-11s %d genes | PC1 %.1f%% PC2 %.1f%% PC3 %.1f%% PC4 %.1f%%\n",
                mx, a, nrow(cts), p$var[1], p$var[2], p$var[3], p$var[4]))
  }
}
dir.create(dirname(COMPONENTS), showWarnings = FALSE, recursive = TRUE)
write.table(do.call(rbind, comp), COMPONENTS, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(do.call(rbind, vars), VARIANCE, sep = "\t", quote = FALSE, row.names = FALSE)
