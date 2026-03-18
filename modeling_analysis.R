
library(tidyverse)
library(MatchIt)
library(tableone)
library(survey)
library(broom)


detect_script_file <- function() {
  # try a few ways to find where this script lives
  file_arg <- "--file="
  cmd_args <- commandArgs(trailingOnly = FALSE)
  file_match <- grep(paste0("^", file_arg), cmd_args, value = TRUE)

  if (length(file_match) > 0) {
    return(normalizePath(sub(file_arg, "", file_match[1]), winslash = "/", mustWork = FALSE))
  }

  frame_files <- vapply(
    sys.frames(),
    function(env) {
      ofile <- env$ofile
      if (is.null(ofile) || !nzchar(ofile)) {
        ""
      } else {
        normalizePath(ofile, winslash = "/", mustWork = FALSE)
      }
    },
    character(1)
  )

  if (any(nzchar(frame_files))) {
    return(frame_files[which(nzchar(frame_files))[1]])
  }

  if (requireNamespace("rstudioapi", quietly = TRUE) &&
      isTRUE(tryCatch(rstudioapi::isAvailable(), error = function(e) FALSE))) {
    active_path <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (nzchar(active_path)) {
      return(normalizePath(active_path, winslash = "/", mustWork = FALSE))
    }
  }

  ""
}

locate_project_dir <- function() {
  # find repo root from script path or cwd
  script_file <- detect_script_file()
  candidates <- c(
    if (nzchar(script_file)) dirname(script_file) else character(0),
    normalizePath(getwd(), winslash = "/", mustWork = FALSE)
  )
  candidates <- unique(candidates[nzchar(candidates)])

  for (candidate in candidates) {
    if (file.exists(file.path(candidate, "overleaf", "main.tex"))) {
      return(candidate)
    }
  }

  stop(
    "Could not locate the project root containing overleaf/main.tex. ",
    "Run this script from the repository root or via Rscript benzos_modeling_analysis.R."
  )
}

clip_ps <- function(p, eps = 1e-3) {
  # keep ps away from 0 and 1
  pmin(pmax(p, eps), 1 - eps)
}

extract_smd_tbl <- function(table_obj, label) {
  # tableone gives smds back in a weird shape sometimes
  smd_raw <- ExtractSmd(table_obj)
  smd_mat <- as.matrix(smd_raw)

  if (is.null(dim(smd_mat))) {
    smd_mat <- matrix(smd_mat, ncol = 1)
  }

  var_names <- rownames(smd_mat)
  if (is.null(var_names)) {
    var_names <- names(smd_raw)
  }
  if (is.null(var_names)) {
    var_names <- paste0("var_", seq_len(nrow(smd_mat)))
  }

  tibble(
    variable = var_names,
    !!label := as.numeric(smd_mat[, 1])
  )
}

effect_from_model <- function(fit, label, estimand, outcome_label) {
  # grab just the treatment row
  broom::tidy(fit, conf.int = TRUE) %>%
    filter(term == "treatment") %>%
    transmute(
      method = label,
      estimand = estimand,
      outcome = outcome_label,
      estimate,
      conf.low,
      conf.high
    )
}

aipw_continuous <- function(dat, outcome, covars, outcome_label) {
  # dr ate: ps model + outcome model
  ps_formula <- reformulate(covars, response = "treatment")
  out_formula <- reformulate(c("treatment", covars), response = outcome)

  ps_fit <- glm(ps_formula, data = dat, family = binomial())
  out_fit <- lm(out_formula, data = dat)

  ps <- clip_ps(predict(ps_fit, type = "response"))

  new1 <- dat
  new1$treatment <- 1L
  new0 <- dat
  new0$treatment <- 0L

  mu1 <- predict(out_fit, newdata = new1)
  mu0 <- predict(out_fit, newdata = new0)
  y <- dat[[outcome]]
  x <- dat$treatment

  psi <- (mu1 - mu0) + x * (y - mu1) / ps - (1 - x) * (y - mu0) / (1 - ps)
  ate <- mean(psi)
  se <- sd(psi) / sqrt(length(psi))

  tibble(
    method = "AIPW",
    estimand = "ATE",
    outcome = outcome_label,
    estimate = ate,
    conf.low = ate - 1.96 * se,
    conf.high = ate + 1.96 * se
  )
}

fit_ps_design <- function(dat, covars, trim_weights = TRUE, weight_trim_quantiles = c(0.01, 0.99)) {
  # fit ps and build stabilized weights
  ps_formula <- reformulate(covars, response = "treatment")
  ps_fit <- glm(ps_formula, data = dat, family = binomial())

  dat <- dat %>%
    mutate(ps = clip_ps(predict(ps_fit, type = "response")))

  treat_prob <- mean(dat$treatment)
  dat <- dat %>%
    mutate(
      sw = if_else(
        treatment == 1,
        treat_prob / ps,
        (1 - treat_prob) / (1 - ps)
      )
    )

  if (trim_weights) {
    # trim the crazy weights a bit
    caps <- quantile(dat$sw, probs = weight_trim_quantiles, na.rm = TRUE)
    dat <- dat %>%
      mutate(sw_trim = pmin(pmax(sw, caps[[1]]), caps[[2]]))
  } else {
    dat <- dat %>%
      mutate(sw_trim = sw)
  }

  list(data = dat, ps_fit = ps_fit)
}

estimate_suite <- function(
  dat,
  covars,
  outcome = "los_days",
  outcome_label = "Length of stay (days)",
  caliper_width = 0.2,
  weight_trim_quantiles = c(0.01, 0.99)
) {
  # main wrapper for naive / matched / iptw / aipw
  dat <- dat %>%
    drop_na(all_of(c("treatment", outcome, covars))) %>%
    mutate(treatment = as.integer(treatment))

  ps_obj <- fit_ps_design(dat, covars, trim_weights = TRUE, weight_trim_quantiles = weight_trim_quantiles)
  design_dat <- ps_obj$data
  ps_formula <- reformulate(covars, response = "treatment")
  outcome_formula <- reformulate("treatment", response = outcome)

  # raw balance before any adjustment
  tab_unadj <- CreateTableOne(
    vars = covars,
    strata = "treatment",
    data = design_dat,
    test = FALSE
  )

  m.out <- matchit(
    ps_formula,
    data = design_dat,
    method = "nearest",
    ratio = 1,
    estimand = "ATT",
    caliper = caliper_width
  )

  matched <- match.data(m.out)

  # weighted balance after ps weighting
  tab_match <- CreateTableOne(
    vars = covars,
    strata = "treatment",
    data = matched,
    test = FALSE
  )

  design_iptw <- svydesign(
    ids = ~1,
    data = design_dat,
    weights = ~sw_trim
  )

  # weighted balance after ps weighting
  tab_iptw <- svyCreateTableOne(
    vars = covars,
    strata = "treatment",
    data = design_iptw,
    test = FALSE
  )

  fit_naive <- lm(outcome_formula, data = design_dat)
  fit_att <- lm(outcome_formula, data = matched)
  fit_ate <- lm(outcome_formula, data = design_dat, weights = sw_trim)

  # stack the smds for the love plot
  smd_dat <- extract_smd_tbl(tab_unadj, "Unadjusted") %>%
    full_join(extract_smd_tbl(tab_match, "Matched"), by = "variable") %>%
    full_join(extract_smd_tbl(tab_iptw, "IPTW"), by = "variable") %>%
    pivot_longer(-variable, names_to = "design", values_to = "smd")

  effects <- bind_rows(
    effect_from_model(fit_naive, "Unadjusted difference", "Association", outcome_label),
    effect_from_model(fit_att, "Matched ATT", "ATT", outcome_label),
    effect_from_model(fit_ate, "IPTW ATE", "ATE", outcome_label),
    aipw_continuous(design_dat, outcome, covars, outcome_label)
  )

  # this is all the reporting script needs from the main fit
  list(
    design_data = design_dat,
    effects = effects,
    smd = smd_dat
  )
}

subgroup_effects <- function(dat, subgroup_var, subgroup_label) {
  # run weighted lm inside each subgroup
  dat <- dat %>%
    filter(!is.na(.data[[subgroup_var]]))

  split(dat, dat[[subgroup_var]]) %>%
    imap_dfr(function(ds, lvl) {
      # skip tiny or one-arm subgroups
      if (nrow(ds) < 20 || n_distinct(ds$treatment) < 2) {
        return(tibble())
      }

      fit <- lm(los_days ~ treatment, data = ds, weights = sw_trim)
      broom::tidy(fit, conf.int = TRUE) %>%
        filter(term == "treatment") %>%
        transmute(
          modifier = subgroup_label,
          level = as.character(lvl),
          estimate,
          conf.low,
          conf.high,
          n = nrow(ds)
        )
    })
}

fit_sensitivity_spec <- function(dat, covars, label, outcome_transform = c("raw", "log")) {
  # keep this simple: same ps setup, alt outcome/spec
  outcome_transform <- match.arg(outcome_transform)

  ds <- dat %>%
    drop_na(all_of(c("treatment", "los_days", covars))) %>%
    mutate(
      treatment = as.integer(treatment),
      spec_outcome = if (outcome_transform == "log") log1p(los_days) else los_days
    )

  ps_obj <- fit_ps_design(ds, covars)
  fit <- lm(spec_outcome ~ treatment, data = ps_obj$data, weights = sw_trim)

  broom::tidy(fit, conf.int = TRUE) %>%
    filter(term == "treatment") %>%
    transmute(
      specification = label,
      estimate,
      conf.low,
      conf.high
    )
}

project_dir <- locate_project_dir()
derived_dir <- file.path(project_dir, "data", "processed", "benzos_edvitals")
input_path <- file.path(derived_dir, "benzos_analysis_inputs_edvitals.rds")
output_path <- file.path(derived_dir, "benzos_analysis_results_edvitals.rds")

# expect the data step to have run already
if (!file.exists(input_path)) {
  stop("Missing processed input file: ", input_path, ". Run benzos_data_processing.R first.")
}

analysis_inputs <- readRDS(input_path)

# pull out the pieces we need
primary_ds <- analysis_inputs$primary_ds
monotherapy_ds <- analysis_inputs$monotherapy_ds
primary_covars <- analysis_inputs$primary_covars

# main los analyses
primary_suite <- estimate_suite(primary_ds, primary_covars)

# subgroup checks used in the paper table
heterogeneity_effects <- bind_rows(
  subgroup_effects(primary_suite$design_data, "age_group", "Age"),
  subgroup_effects(primary_suite$design_data, "hr_group", "ED heart rate"),
  subgroup_effects(primary_suite$design_data, "sbp_group", "ED systolic BP"),
  subgroup_effects(primary_suite$design_data, "dbp_group", "ED diastolic BP"),
  subgroup_effects(primary_suite$design_data, "diag_group", "Clinical Complexity")
)

# just the two sensitivity checks we kept
sensitivity_effects <- bind_rows(
  fit_sensitivity_spec(monotherapy_ds, primary_covars, "Monotherapy cohort"),
  fit_sensitivity_spec(primary_ds, primary_covars, "Full log-transformed cohort", outcome_transform = "log")
)

# keep the saved object small and paper-focused
analysis_results <- list(
  # top-line counts for the tex macros
  counts = list(
    analysis_n = nrow(primary_ds),
    treated_n = sum(primary_ds$treatment == 1, na.rm = TRUE),
    control_n = sum(primary_ds$treatment == 0, na.rm = TRUE)
  ),
  # weighted primary cohort
  design_data = primary_suite$design_data,
  # table 2 / appendix fig
  main_effects = primary_suite$effects,
  # figure 4
  smd = primary_suite$smd,
  # table 3
  heterogeneity_effects = heterogeneity_effects,
  # table 4
  sensitivity_effects = sensitivity_effects
)

# save one compact object for the reporting script
saveRDS(analysis_results, output_path)

cat("Saved analysis results to:", output_path, "\n")
cat("Analysis cohort N =", analysis_results$counts$analysis_n, "\n")
cat("Phenobarbital-first N =", analysis_results$counts$treated_n, "\n")
cat("Benzodiazepine-first N =", analysis_results$counts$control_n, "\n")
