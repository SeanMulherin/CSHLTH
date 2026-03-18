
library(tidyverse)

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
    "Run this script from the repository root or via Rscript benzos_latex_outputs.R."
  )
}

fmt_num <- function(x, digits = 2) {
  # tiny format helpers for tables/macros
  ifelse(is.na(x), "NA", format(round(x, digits), nsmall = digits))
}

fmt_ci <- function(lwr, upr, digits = 2) {
  paste0("[", fmt_num(lwr, digits), ", ", fmt_num(upr, digits), "]")
}

fmt_pct <- function(num, denom, digits = 1) {
  if (is.na(denom) || denom == 0) {
    return("NA")
  }
  paste0(scales::comma(num), " (", fmt_num(100 * num / denom, digits), "%)")
}

fmt_mean_sd <- function(x, digits = 1) {
  x <- x[!is.na(x)]
  if (!length(x)) {
    return("NA")
  }
  paste0(fmt_num(mean(x), digits), " (", fmt_num(sd(x), digits), ")")
}

fmt_median_iqr <- function(x, digits = 1) {
  x <- x[!is.na(x)]
  if (!length(x)) {
    return("NA")
  }
  qs <- quantile(x, probs = c(0.25, 0.5, 0.75), na.rm = TRUE)
  paste0(fmt_num(qs[[2]], digits), " [", fmt_num(qs[[1]], digits), ", ", fmt_num(qs[[3]], digits), "]")
}

latex_escape <- function(x) {
  # enough escaping for these simple tables
  x <- as.character(x)
  x <- str_replace_all(x, fixed("\\"), "\\\\textbackslash{}")
  x <- str_replace_all(x, "([%&_#])", "\\\\\\1")
  x
}

write_results_tex <- function(primary_effects, analysis_n, treated_n, control_n, path) {
  # write the small macro file main.tex reads
  aipw_row <- primary_effects %>%
    filter(method == "AIPW") %>%
    slice(1)

  att_row <- primary_effects %>%
    filter(method == "Matched ATT") %>%
    slice(1)

  tex_lines <- c(
    paste0("\\renewcommand{\\AnalysisN}{", analysis_n, "}"),
    paste0("\\renewcommand{\\TreatedN}{", treated_n, "}"),
    paste0("\\renewcommand{\\ControlN}{", control_n, "}"),
    paste0("\\renewcommand{\\PrimaryATE}{", fmt_num(aipw_row$estimate), "}"),
    paste0("\\renewcommand{\\PrimaryATECI}{", fmt_ci(aipw_row$conf.low, aipw_row$conf.high), "}"),
    paste0("\\renewcommand{\\MatchedATT}{", fmt_num(att_row$estimate), "}"),
    paste0("\\renewcommand{\\MatchedATTCI}{", fmt_ci(att_row$conf.low, att_row$conf.high), "}")
  )

  writeLines(tex_lines, path)
}

write_tex_table <- function(body, headers, align, path, caption, label, note = NULL, escape_caption = TRUE) {
  # tiny latex table writer so i dont hand edit tex
  row_lines <- apply(body, 1, function(row) {
    paste(latex_escape(row), collapse = " & ")
  })

  tex_lines <- c(
    "\\begin{table}[htbp]",
    "\\centering",
    "\\begingroup",
    "\\small",
    "\\setlength{\\tabcolsep}{5pt}",
    "\\renewcommand{\\arraystretch}{1.12}",
    paste0("\\begin{tabular}{", align, "}"),
    "\\toprule",
    paste0(paste(headers, collapse = " & "), " \\\\"),
    "\\midrule",
    paste0(row_lines, " \\\\"),
    "\\bottomrule",
    "\\end{tabular}",
    "\\endgroup"
  )

  if (!is.null(note)) {
    tex_lines <- c(
      tex_lines,
      paste0("\\par\\vspace{0.35em}\\raggedright\\footnotesize ", latex_escape(note))
    )
  }

  tex_lines <- c(
    tex_lines,
    paste0("\\caption{", if (escape_caption) latex_escape(caption) else caption, "}"),
    paste0("\\label{", label, "}"),
    "\\end{table}"
  )

  writeLines(tex_lines, path)
}

save_plot <- function(plot_obj, filename, fig_dir, width = 7, height = 5) {
  # one place to keep plot export settings
  ggsave(
    filename = file.path(fig_dir, filename),
    plot = plot_obj,
    width = width,
    height = height,
    dpi = 300,
    bg = "white"
  )
}

make_baseline_table <- function(dat) {
  # build table 1 from the final analysis cohort
  insurance_levels <- dat %>%
    count(insurance, sort = TRUE) %>%
    pull(insurance) %>%
    as.character()

  summarize_group <- function(ds) {
    # append insurance rows after the core summary rows
    insurance_rows <- tibble(
      Characteristic = paste0("Insurance: ", insurance_levels, ", n (%)"),
      Value = map_chr(
        insurance_levels,
        ~ fmt_pct(sum(as.character(ds$insurance) == .x, na.rm = TRUE), nrow(ds))
      )
    )

    tibble(
      Characteristic = c(
        "Admissions, n",
        "Age, mean (SD)",
        "Female, n (%)",
        "Hospital LOS, median [IQR]",
        "Diagnosis count, median [IQR]",
        "Heart rate, median [IQR]",
        "Systolic BP, median [IQR]",
        "Diastolic BP, median [IQR]",
        "Time to first medication (h), median [IQR]"
      ),
      Value = c(
        scales::comma(nrow(ds)),
        fmt_mean_sd(ds$anchor_age),
        fmt_pct(sum(as.character(ds$gender) == "F", na.rm = TRUE), nrow(ds)),
        fmt_median_iqr(ds$los_days),
        fmt_median_iqr(ds$num_diagnoses),
        fmt_median_iqr(ds$ed_heartrate),
        fmt_median_iqr(ds$ed_sbp),
        fmt_median_iqr(ds$ed_dbp),
        fmt_median_iqr(as.numeric(difftime(ds$index_time, ds$edregtime, units = "hours")))
      )
    ) %>%
      bind_rows(insurance_rows)
  }

  overall <- summarize_group(dat) %>%
    rename(Overall = Value)

  benzo <- summarize_group(filter(dat, treatment == 0)) %>%
    rename(`Benzo first` = Value)

  pheno <- summarize_group(filter(dat, treatment == 1)) %>%
    rename(`Phenobarbital first` = Value)

  overall %>%
    left_join(benzo, by = "Characteristic") %>%
    left_join(pheno, by = "Characteristic")
}

make_effect_table <- function(main_effects) {
  # table 2
  main_effects %>%
    transmute(
      Analysis = method,
      Outcome = outcome,
      Estimate = fmt_num(estimate),
      `95\\% CI` = fmt_ci(conf.low, conf.high)
    )
}

make_heterogeneity_table <- function(heterogeneity_effects) {
  # table 3
  heterogeneity_effects %>%
    transmute(
      Metric = case_when(
        str_remove(modifier, "^ED ") == "heart rate" ~ "Heart Rate",
        str_remove(modifier, "^ED ") == "systolic BP" ~ "Systolic BP",
        str_remove(modifier, "^ED ") == "diastolic BP" ~ "Diastolic BP",
        TRUE ~ str_remove(modifier, "^ED ")
      ),
      N = scales::comma(n),
      Subgroup = level,
      Estimate = fmt_num(estimate),
      `95\\% CI` = fmt_ci(conf.low, conf.high)
    )
}

make_sensitivity_table <- function(sensitivity_effects) {
  # table 4
  sensitivity_effects %>%
    transmute(
      Analysis = specification,
      Estimate = fmt_num(estimate),
      `95\\% CI` = fmt_ci(conf.low, conf.high)
    )
}

project_dir <- locate_project_dir()
derived_dir <- file.path(project_dir, "data", "processed", "benzos_edvitals")
input_path <- file.path(derived_dir, "benzos_analysis_inputs_edvitals.rds")
results_path <- file.path(derived_dir, "benzos_analysis_results_edvitals.rds")

# expect the first two scripts to have run already
if (!file.exists(input_path)) {
  stop("Missing processed input file: ", input_path, ". Run benzos_data_processing.R first.")
}
if (!file.exists(results_path)) {
  stop("Missing analysis results file: ", results_path, ". Run benzos_modeling_analysis.R first.")
}

analysis_inputs <- readRDS(input_path)
analysis_results <- readRDS(results_path)

# where overleaf reads from
fig_dir <- file.path(project_dir, "overleaf", "figures")
table_dir <- file.path(project_dir, "overleaf", "tables")
result_tex_path <- file.path(project_dir, "overleaf", "results-edvitals.tex")

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

pal_salmon <- "salmon"
pal_skyblue <- "skyblue"
pal_darkgreen <- "darkgreen"
pal_firebrick <- "firebrick"

# same look as the original script
plot_theme <- theme_minimal(base_size = 11) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    plot.title.position = "plot",
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5),
    axis.title = element_text()
  )

primary_ds <- analysis_inputs$primary_ds
main_effects <- analysis_results$main_effects
heterogeneity_effects <- analysis_results$heterogeneity_effects
sensitivity_effects <- analysis_results$sensitivity_effects

# build the paper tables from the saved objects
baseline_table <- make_baseline_table(primary_ds)
effect_table <- make_effect_table(main_effects)
heterogeneity_table <- make_heterogeneity_table(heterogeneity_effects)
sensitivity_table <- make_sensitivity_table(sensitivity_effects)

# write the files overleaf actually pulls in
# top-line numbers for the manuscript text
write_results_tex(
  primary_effects = main_effects,
  analysis_n = analysis_results$counts$analysis_n,
  treated_n = analysis_results$counts$treated_n,
  control_n = analysis_results$counts$control_n,
  path = result_tex_path
)

write_tex_table(
  body = baseline_table,
  headers = c("Metric", "Overall", "Benzo first", "Pheno first"),
  align = ">{\\raggedright\\arraybackslash}p{5.5cm}ccc",
  path = file.path(table_dir, "baseline-summary-edvitals.tex"),
  caption = "Descriptive characteristics of the studied cohort. ED heart rate and blood pressure are measured using triage values linked to each admission through the ED stay table.",
  label = "tab:baseline"
)

# main los results
write_tex_table(
  body = effect_table,
  headers = c("Analysis", "Outcome", "Estimate", "95\\% CI"),
  align = ">{\\raggedright\\arraybackslash}m{4.0cm}>{\\raggedright\\arraybackslash}m{4.6cm}cc",
  path = file.path(table_dir, "effect-summary-edvitals.tex"),
  caption = "Primary LOS estimates. Negative values indicate shorter LOS under phenobarbital-first treatment. See Figure~\\ref{fig:main-effects-appendix} for a visual portrayal.",
  label = "tab:effects",
  escape_caption = FALSE
)

# subgroup table
write_tex_table(
  body = heterogeneity_table,
  headers = c("Metric", "N", "Subgroup", "Estimate", "95\\% CI"),
  align = ">{\\raggedright\\arraybackslash}m{3.5cm}>{\\raggedleft\\arraybackslash}m{0.9cm}>{\\raggedright\\arraybackslash}m{3.1cm}cc",
  path = file.path(table_dir, "heterogeneity-summary-edvitals.tex"),
  caption = paste0(
    "Pre-specified heterogeneity in the effect of first-line phenobarbital on LOS. SBP groups are defined by a ",
    analysis_inputs$config$sbp_threshold,
    " mmHg cutoff; DBP groups are defined by a ",
    analysis_inputs$config$dbp_threshold,
    " mmHg cutoff; and clinical complexity groups using diagnosis count, ",
    analysis_inputs$complexity$note_text,
    "."
  ),
  label = "tab:heterogeneity"
)

# sensitivity table
write_tex_table(
  body = sensitivity_table,
  headers = c("Analysis", "Estimate", "95\\% CI"),
  align = ">{\\raggedright\\arraybackslash}m{5.8cm}cc",
  path = file.path(table_dir, "sensitivity-summary-edvitals.tex"),
  caption = "Sensitivity analyses under a strict monotherapy cohort and a log-transformed LOS outcome.",
  label = "tab:sensitivity"
)

# current paper figures
ps_overlap_plot <- analysis_results$design_data %>%
  # ps comes from the modeling script
  mutate(treatment_label = if_else(treatment == 1, "Phenobarbital first", "Benzodiazepine first")) %>%
  ggplot(aes(x = ps, fill = treatment_label)) +
  geom_density(alpha = 0.5, color = NA) +
  scale_fill_manual(values = c(pal_salmon, pal_skyblue), name = NULL) +
  labs(
    title = "Propensity score overlap",
    x = "Estimated propensity score",
    y = "Density"
  ) +
  plot_theme

# love plot for balance
love_plot <- analysis_results$smd %>%
  mutate(
    variable = recode(
      variable,
      anchor_age = "Age",
      gender = "Sex",
      num_diagnoses = "Diagnosis Count",
      insurance = "Insurance",
      ed_heartrate = "ED Heart Rate",
      ed_sbp = "ED Systolic BP",
      ed_dbp = "ED Diastolic BP"
    ),
    variable = fct_reorder(variable, smd)
  ) %>%
  ggplot(aes(x = smd, y = variable, color = design)) +
  geom_vline(xintercept = 0.1, linetype = "dashed", color = "gray40") +
  geom_point(size = 2) +
  scale_color_manual(
    values = c(
      Unadjusted = pal_firebrick,
      Matched = pal_salmon,
      IPTW = pal_darkgreen
    ),
    name = NULL
  ) +
  labs(
    title = "Absolute Standardized Mean Differences for Baseline Covariates",
    x = "Absolute standardized mean difference",
    y = NULL
  ) +
  plot_theme

# appendix forest plot
main_effects_plot <- main_effects %>%
  mutate(method = factor(method, levels = rev(method))) %>%
  ggplot(aes(x = estimate, y = method)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "gray40") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.15, color = pal_salmon) +
  geom_point(size = 2.5, color = pal_salmon) +
  labs(
    title = "Primary effect estimates for hospital length of stay",
    x = "Effect on LOS (days)",
    y = NULL
  ) +
  plot_theme

# timing histogram from the primary cohort
timing_plot <- primary_ds %>%
  mutate(hours_to_index = as.numeric(difftime(index_time, edregtime, units = "hours"))) %>%
  ggplot(aes(x = hours_to_index, fill = factor(treatment))) +
  geom_histogram(position = "identity", alpha = 0.55, bins = 20, color = "white") +
  scale_fill_manual(
    values = c(pal_skyblue, pal_salmon),
    labels = c("Benzodiazepine First", "Phenobarbital First"),
    name = NULL
  ) +
  labs(
    title = "Timing of first qualifying AWS medication",
    x = "Hours from ED registration to first qualifying medication",
    y = "Admissions"
  ) +
  plot_theme

# save the exact filenames main.tex expects
save_plot(ps_overlap_plot, "propensity-overlap-edvitals.png", fig_dir, width = 7, height = 4.25)
save_plot(love_plot, "covariate-balance-edvitals.png", fig_dir, width = 7, height = 4.75)
save_plot(main_effects_plot, "main-effects-forest-edvitals.png", fig_dir, width = 7, height = 4.5)
save_plot(timing_plot, "treatment-timing.png", fig_dir, width = 7, height = 4.5)

cat("Saved results macros to:", result_tex_path, "\n")
cat("Saved tables to:", table_dir, "\n")
cat("Saved figures to:", fig_dir, "\n")
