# =============================================================================
# contrasts.R - the study design and its contrasts, defined once.
#
# Sourced by multiverse.R. A contrast is a list with:
#   col        the rows of the design that enter
#   fits       the declared fallback chain: model forms in order of preference,
#              each with
#                full_formula     the full formula
#                reduced_formula  NULL for a Wald test; the nested formula for
#                                 a likelihood-ratio test
#                contrast         c(factor, level, reference) for Wald, NULL for LRT
#   group_var  the factor whose sides are compared, to count them
#
# The fallback is recorded in the output: a fit that fails silently would leave
# a hole in the multiverse that reads as "not significant".
# =============================================================================

# The smaller side decides: a contrast of 34 samples whose case side has 3 does
# not support a claim.
smaller_group_size <- function(col, column) {
  t <- table(droplevels(factor(col[[column]])))
  if (length(t) < 2) return(0L)
  as.integer(min(t))
}

design_contrasts <- function(d, split_pairs, with_demographics = FALSE) {
  s <- list()

  # ---- A. paired, within patient --------------------------------------------
  # The patient is a fixed effect. The sequencing run does not fit: it is
  # constant within most patients and the design matrix loses rank. Age and sex
  # are constant within patient, which is already in the model.
  paired <- function(sel) {
    sel$person <- droplevels(factor(sel$person))
    sel$time   <- factor(sel$time, levels = c("BEFORE", "AFTER"))
    list(col = sel, group_var = "time",
         fits = list(list(full_formula = ~ person + time, reduced_formula = NULL,
                             contrast = c("time", "AFTER", "BEFORE"))))
  }
  pa <- d[d$has_both_times, ]
  s[["paired_AFTER_vs_BEFORE"]]       <- paired(pa)
  s[["paired_without_split_pairs"]]   <- paired(pa[!pa$person %in% split_pairs, ])
  for (dx in c("OSA", "COPD", "ILD"))
    s[[sprintf("paired_%s", dx)]] <- paired(pa[pa$diagnosis == dx, ])
  # without the pilot run (run 9); a pair broken by the pilot goes entirely
  pa_np <- pa[!pa$person %in% unique(pa$person[pa$run == "9"]), ]
  s[["paired_without_pilot"]] <- paired(pa_np)

  # ---- cross-sectional --------------------------------------------------------
  # `g` is always the two-level factor being contrasted, reference first.
  cross <- function(sel, label_of, ref, alt) {
    sel$g <- factor(label_of(sel), levels = c(ref, alt))
    sel <- sel[!is.na(sel$g), ]
    sel$run <- droplevels(factor(sel$run))
    if (with_demographics) sel$sex <- droplevels(factor(sel$sex))
    forms <- if (with_demographics) list(~ run + sex + age_z + g, ~ run + g, ~ g)
             else list(~ run + g, ~ g)
    list(col = sel, group_var = "g", uses_demographics = TRUE,
         fits = lapply(forms, function(f)
           list(full_formula = f, reduced_formula = NULL, contrast = c("g", alt, ref))))
  }
  case_control <- function(sel) cross(
    sel, function(x) ifelse(x$group == "CONTROL", "CONTROL", "CASE"), "CONTROL", "CASE")

  # B. cases against controls, diagnoses pooled
  for (tt in c("AFTER", "BEFORE"))
    s[[sprintf("%s_vs_CONTROL", tt)]] <- case_control(d[d$group == "CONTROL" | d$time == tt, ])

  # C. one diagnosis against the controls, at each time
  for (dx in c("OSA", "COPD", "ILD")) {
    for (tt in c("BEFORE", "AFTER")) {
      lab <- sprintf("%s_%s_vs_CONTROL", dx, if (tt == "BEFORE") "baseline" else "followup")
      s[[lab]] <- case_control(d[d$group == "CONTROL" | (d$diagnosis == dx & d$time == tt), ])
    }
  }

  # D. one diagnosis against another, without controls
  dx_vs_dx <- function(a, b, tt) cross(
    d[d$group != "CONTROL" & d$time == tt & d$diagnosis %in% c(a, b), ],
    function(x) x$diagnosis, b, a)
  for (tt in c("BEFORE", "AFTER")) {
    suf <- if (tt == "BEFORE") "baseline" else "followup"
    s[[sprintf("OSA_vs_COPD_%s", suf)]] <- dx_vs_dx("OSA", "COPD", tt)
    s[[sprintf("OSA_vs_ILD_%s", suf)]]  <- dx_vs_dx("OSA", "ILD", tt)
    s[[sprintf("COPD_vs_ILD_%s", suf)]] <- dx_vs_dx("COPD", "ILD", tt)
  }
  # sleep apnea against lung parenchymal disease (COPD and ILD pooled)
  s[["OSA_vs_COPD+ILD_baseline"]] <- cross(
    d[d$group != "CONTROL" & d$time == "BEFORE" & d$diagnosis %in% c("OSA", "COPD", "ILD"), ],
    function(x) ifelse(x$diagnosis == "OSA", "OSA", "PARENCHYMAL"), "PARENCHYMAL", "OSA")

  # ---- both times at once: pseudoreplication, measured ------------------------
  # Patients with two samples would count twice. These contrasts run two ways:
  # collapsed by patient (the two times summed: one patient, one column), and
  # uncollapsed, which is not a result but the measure of how much counting a
  # patient twice would move the p-value.
  both <- function(sel, collapse) {
    x <- case_control(sel)
    x$collapse_by <- if (collapse) "person" else NULL
    x
  }
  for (collapse in c(TRUE, FALSE)) {
    suf <- if (collapse) "" else "_uncollapsed"
    s[[paste0("ALL_cases_vs_CONTROL", suf)]] <- both(d, collapse)
    for (dx in c("OSA", "COPD", "ILD"))
      s[[sprintf("%s_both_times_vs_CONTROL%s", dx, suf)]] <-
        both(d[d$group == "CONTROL" | d$diagnosis == dx, ], collapse)
  }
  # Cannot be collapsed (most patients are on both sides): run only as the
  # comparison term for the paired contrast.
  # Unlike cross(), this contrast keeps age and sex in its first form in both
  # branches of the demographics lever, as in the analysis of the article: here
  # the lever does not change the model, and the main configuration includes them.
  sp <- d[d$group != "CONTROL", ]
  sp$run <- droplevels(factor(sp$run))
  # without the clinical table the first form cannot be built and the next is used
  if ("sex" %in% names(sp)) sp$sex <- droplevels(factor(sp$sex))
  sp$g <- factor(sp$time, levels = c("BEFORE", "AFTER"))
  s[["AFTER_vs_BEFORE_unpaired"]] <- list(
    col = sp, group_var = "g", uses_demographics = TRUE,
    fits = lapply(list(~ run + sex + age_z + g, ~ run + g, ~ g),
                     function(f) list(full_formula = f, reduced_formula = NULL,
                                      contrast = c("g", "AFTER", "BEFORE"))))

  # ---- G. severity of hypoxemia (clinical table) ------------------------------
  # The grade belongs to the patient and does not change between the two times,
  # so it is contrasted at baseline.
  if ("hypoxemia_grade" %in% names(d)) {
    sev <- d[d$group != "CONTROL" & d$time == "BEFORE" &
             d$hypoxemia_grade %in% c("Mild", "Moderate"), ]
    if (nrow(sev) > 0)
      s[["hypoxemia_grade_Mild_vs_Moderate_baseline"]] <- cross(
        sev, function(x) x$hypoxemia_grade, "Mild", "Moderate")
  }

  # ---- E. interactions, by likelihood ratio ----------------------------------
  # The question "does the difference differ" is about the whole term, so it is
  # tested by likelihood ratio, not by the Wald test of one coefficient.
  if ("sex" %in% names(d)) {
    ix <- d[d$group == "CONTROL" | d$time == "BEFORE", ]
    ix$g <- factor(ifelse(ix$group == "CONTROL", "CONTROL", "CASE"), levels = c("CONTROL", "CASE"))
    ix$run <- droplevels(factor(ix$run)); ix$sex <- droplevels(factor(ix$sex))
    s[["interaction_group_x_sex_baseline"]] <- list(
      col = ix, group_var = "g", crossed = c("g", "sex"),
      fits = list(list(full_formula = ~ run + sex + g + g:sex,
                          reduced_formula = ~ run + sex + g, contrast = NULL),
                     list(full_formula = ~ sex + g + g:sex,
                          reduced_formula = ~ sex + g, contrast = NULL)))
  }

  # Time goes in as 0/1, not as a factor: as a factor, R also emits the BEFORE
  # columns of time:diagnosis, which are a linear combination of `person`, and
  # the design loses rank. As a number only the AFTER contribution remains, and
  # its coefficient is the change the paired contrast measures.
  pa_ix <- pa
  pa_ix$person <- droplevels(factor(pa_ix$person))
  pa_ix$post   <- as.integer(pa_ix$time == "AFTER")
  pa_ix$dx     <- droplevels(factor(pa_ix$diagnosis))
  s[["interaction_time_x_diagnosis"]] <- list(
    col = pa_ix, group_var = "post", crossed = c("dx", "person"),
    fits = list(list(full_formula = ~ person + post + post:dx,
                        reduced_formula = ~ person + post, contrast = NULL)))
  if ("sex" %in% names(d)) {
    pa_ix$sex <- droplevels(factor(pa_ix$sex))
    s[["interaction_time_x_sex"]] <- list(
      col = pa_ix, group_var = "post", crossed = c("sex", "person"),
      fits = list(list(full_formula = ~ person + post + post:sex,
                          reduced_formula = ~ person + post, contrast = NULL)))
  }
  # The three-diagnosis version spreads its two degrees of freedom over COPD and
  # a handful of ILD pairs; the two-sided version leaves ILD out.
  pa_oc <- pa_ix[pa_ix$dx %in% c("OSA", "COPD"), ]
  pa_oc$person <- droplevels(factor(pa_oc$person))
  pa_oc$dx <- droplevels(factor(pa_oc$dx, levels = c("COPD", "OSA")))
  s[["interaction_time_x_OSA_vs_COPD"]] <- list(
    col = pa_oc, group_var = "post", crossed = c("dx", "person"),
    fits = list(list(full_formula = ~ person + post + post:dx,
                        reduced_formula = ~ person + post, contrast = NULL)))

  # ---- F. omnibus: the whole factor at once -----------------------------------
  om4 <- d[d$group == "CONTROL" | d$time == "BEFORE", ]
  om4$group <- droplevels(factor(om4$group,
                                 levels = c("CONTROL", sort(setdiff(unique(om4$group), "CONTROL")))))
  om4$run <- droplevels(factor(om4$run))
  s[["omnibus_four_groups"]] <- list(
    col = om4, group_var = "group",
    fits = list(list(full_formula = ~ run + group, reduced_formula = ~ run, contrast = NULL),
                   list(full_formula = ~ group, reduced_formula = ~ 1, contrast = NULL)))
  om3 <- d[d$group != "CONTROL" & d$time == "BEFORE" & d$diagnosis %in% c("OSA", "COPD", "ILD"), ]
  om3$diagnosis <- droplevels(factor(om3$diagnosis))
  om3$run <- droplevels(factor(om3$run))
  s[["omnibus_three_diagnoses"]] <- list(
    col = om3, group_var = "diagnosis",
    fits = list(list(full_formula = ~ run + diagnosis, reduced_formula = ~ run, contrast = NULL),
                   list(full_formula = ~ diagnosis, reduced_formula = ~ 1, contrast = NULL)))

  for (lab in names(s)) {
    # in a collapsed contrast the smaller side is counted in patients
    base <- if (is.null(s[[lab]]$collapse_by)) s[[lab]]$col
            else s[[lab]]$col[!duplicated(s[[lab]]$col[[s[[lab]]$collapse_by]]), ]
    k <- smaller_group_size(base, s[[lab]]$group_var)
    if (k < 1) stop(sprintf("contrast %s has fewer than two sides", lab), call. = FALSE)
    s[[lab]]$n_smaller_group <- k
    # only cross() looks at with_demographics; running the other contrasts in
    # both branches would fill the denominator with identical copies
    if (is.null(s[[lab]]$uses_demographics)) s[[lab]]$uses_demographics <- FALSE
    s[[lab]]$unit_of_observation <- if (!is.null(s[[lab]]$collapse_by)) "patient" else "sample"
    s[[lab]]$n_pacientes <- length(unique(s[[lab]]$col$person))
    # an interaction rests on the smallest cell of the cross, not on its sides
    s[[lab]]$n_smallest_cell <- if (is.null(s[[lab]]$crossed)) k else {
      cr <- s[[lab]]$crossed
      if (identical(cr[2], "person")) {
        u <- base[!duplicated(base$person), ]
        min(table(droplevels(factor(u[[cr[1]]]))))
      } else {
        min(table(droplevels(factor(base[[cr[1]]])), droplevels(factor(base[[cr[2]]]))))
      }
    }
  }
  s
}

# =============================================================================
# The design, also defined once: `has_both_times` and the split pairs are what
# every n depends on.
#   samples    config/samples.tsv
#   clinical   the clinical table (library, sex, age, hypoxemia_grade), or NULL
#   convention how the technical replicates (two libraries of the same patient
#              and time) are handled:
#                deepest     keep the deeper library
#                shallowest  keep the shallower one (comparison term only)
#                all         keep both, counting the point twice
#                summed      sum both into one column, named after the deeper
#                            one: the main convention
# =============================================================================
study_design <- function(samples, clinical = NULL, convention = "summed") {
  h <- read.delim(samples, stringsAsFactors = FALSE, colClasses = c(run = "character"))
  d <- h[h$in_differential_design %in% c(TRUE, "True"), ]
  d$time[d$group == "CONTROL"] <- "CONTROL"
  stopifnot(convention %in% c("deepest", "shallowest", "all", "summed"))
  sum_map <- NULL
  if (convention == "summed") {
    d <- d[order(-d$read_pairs), ]
    key <- paste(d$person, d$time)
    sum_map <- setNames(d$library[match(key, key)], d$library)
    d <- d[!duplicated(key), ]
  } else if (convention != "all") {
    d <- d[order(if (convention == "deepest") -d$read_pairs else d$read_pairs), ]
    d <- d[!duplicated(paste(d$person, d$time)), ]
  }

  cases <- d[d$group != "CONTROL", ]
  times <- tapply(cases$time, cases$person, unique)
  with_both <- names(times)[sapply(times, function(t) all(c("BEFORE", "AFTER") %in% t))]
  d$has_both_times <- d$person %in% with_both & d$group != "CONTROL"
  nrun <- tapply(cases$run, cases$person, function(x) length(unique(x)))
  split_pairs <- names(nrun)[nrun > 1]

  if (!is.null(clinical)) {
    cv <- read.delim(clinical, stringsAsFactors = FALSE)
    cols <- intersect(c("library", "sex", "age", "hypoxemia_grade", "bmi"), names(cv))
    d <- merge(d, cv[, cols], by = "library", all.x = TRUE, sort = FALSE)
    # no imputation: a value filled in by hand would turn a check into something else
    missing <- d$library[is.na(d$sex) | is.na(d$age)]
    if (length(missing))
      stop(sprintf("sex or age missing for %d libraries in %s: %s. Nothing is imputed.",
                   length(missing), clinical, paste(missing, collapse = ", ")), call. = FALSE)
    d$sex   <- droplevels(factor(d$sex))
    d$age_z <- as.numeric(scale(d$age))
  }
  list(d = d, split_pairs = split_pairs, with_both = with_both, sum_map = sum_map)
}
