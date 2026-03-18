
suppressPackageStartupMessages({
  library(tidyverse)
  library(fst)
  library(lubridate)
})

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
    "Run this script from the repository root or via Rscript benzos_data_processing.R."
  )
}

read_auto_table <- function(base_dir, stem) {
  # prefer fst but fall back to csv if needed
  fst_path <- file.path(base_dir, paste0(stem, ".fst"))
  csv_gz_path <- file.path(base_dir, paste0(stem, ".csv.gz"))
  csv_path <- file.path(base_dir, paste0(stem, ".csv"))

  if (file.exists(fst_path)) {
    return(read_fst(fst_path) %>% as_tibble())
  }
  if (file.exists(csv_gz_path)) {
    return(readr::read_csv(csv_gz_path, show_col_types = FALSE, progress = FALSE))
  }
  if (file.exists(csv_path)) {
    return(readr::read_csv(csv_path, show_col_types = FALSE, progress = FALSE))
  }

  stop("Missing expected table: ", stem, " in ", base_dir)
}

locate_mimic_ed_dir <- function(data_dir) {
  # look in the usual ed dirs before failing
  candidates <- c(
    Sys.getenv("MIMIC_ED_DIR", unset = ""),
    data_dir,
    file.path(dirname(data_dir), "mimic-iv-ed"),
    file.path(dirname(data_dir), "mimic-iv-ed-2.2"),
    file.path(dirname(data_dir), "mimiciv-ed"),
    file.path(data_dir, "ed")
  )
  candidates <- unique(candidates[nzchar(candidates)])

  has_table <- function(path, stem) {
    any(file.exists(file.path(path, paste0(stem, c(".fst", ".csv.gz", ".csv")))))
  }

  for (candidate in candidates) {
    if (has_table(candidate, "edstays") && has_table(candidate, "triage")) {
      return(normalizePath(candidate, winslash = "/", mustWork = FALSE))
    }
  }

  stop(
    "Could not locate MIMIC-IV-ED files for edstays and triage. ",
    "Set MIMIC_ED_DIR to the directory containing those tables before running this script."
  )
}

project_dir <- locate_project_dir()
data_dir <- file.path(project_dir, "data", "miiv")
derived_dir <- file.path(project_dir, "data", "processed", "benzos_edvitals")
dir.create(derived_dir, recursive = TRUE, showWarnings = FALSE)

# save the handoff object here
output_path <- file.path(derived_dir, "benzos_analysis_inputs_edvitals.rds")

# main knobs for this study
trt_window_hours <- 12
sbp_threshold <- 140
dbp_threshold <- 90

aws_icd10_prefix <- "F1023"
aws_icd9_codes <- c("29181", "2910")

pheno_regex <- "phenobarb"
benzo_regex <- "lorazepam|diazepam|clonazepam|chlordiazepoxide|oxazepam|midazolam"

# core hosp tables
adm <- read_fst(file.path(data_dir, "admissions.fst")) %>%
  as_tibble() %>%
  select(subject_id, hadm_id, admittime, dischtime, insurance, edregtime) %>%
  mutate(
    admittime = as.POSIXct(admittime),
    dischtime = as.POSIXct(dischtime),
    edregtime = as.POSIXct(edregtime),
    insurance = as.factor(insurance)
  )

pat <- read_fst(file.path(data_dir, "patients.fst")) %>%
  as_tibble() %>%
  select(subject_id, gender, anchor_age) %>%
  mutate(gender = as.factor(gender))

diag <- read_fst(file.path(data_dir, "diagnoses_icd.fst")) %>%
  as_tibble() %>%
  select(hadm_id, icd_code, icd_version) %>%
  mutate(icd_code = str_remove_all(icd_code, "\\."))

emar <- read_fst(file.path(data_dir, "emar.fst")) %>%
  as_tibble() %>%
  select(hadm_id, charttime, medication) %>%
  mutate(
    charttime = as.POSIXct(charttime),
    med_lower = str_to_lower(medication)
  )

# start from ed admits with a usable los
ed_adm <- adm %>%
  filter(!is.na(edregtime)) %>%
  mutate(los_days = as.numeric(difftime(dischtime, admittime, units = "days"))) %>%
  filter(!is.na(los_days), los_days > 0)

aws_hadm <- diag %>%
  filter(
    (icd_version == 10 & str_starts(icd_code, aws_icd10_prefix)) |
      (icd_version == 9 & icd_code %in% aws_icd9_codes)
  ) %>%
  distinct(hadm_id) %>%
  pull(hadm_id)

# aws adult cohort
cohort0 <- ed_adm %>%
  filter(hadm_id %in% aws_hadm) %>%
  left_join(pat, by = "subject_id") %>%
  filter(anchor_age >= 18)

# meds we care about inside the treatment window
meds_in_window <- emar %>%
  inner_join(cohort0 %>% select(hadm_id, edregtime), by = "hadm_id") %>%
  filter(
    !is.na(charttime),
    charttime >= edregtime,
    charttime <= edregtime + hours(trt_window_hours)
  ) %>%
  mutate(
    is_pheno = str_detect(med_lower, pheno_regex),
    is_benzo = str_detect(med_lower, benzo_regex)
  ) %>%
  filter(is_pheno | is_benzo)

# get first seen time for each med class
first_pheno <- meds_in_window %>%
  filter(is_pheno) %>%
  group_by(hadm_id) %>%
  summarise(first_pheno_time = min(charttime), .groups = "drop")

first_benzo <- meds_in_window %>%
  filter(is_benzo) %>%
  group_by(hadm_id) %>%
  summarise(first_benzo_time = min(charttime), .groups = "drop")

# define first-drug vs monotherapy treatment labels
timing_ds <- cohort0 %>%
  left_join(first_pheno, by = "hadm_id") %>%
  left_join(first_benzo, by = "hadm_id") %>%
  mutate(
    has_pheno_window = !is.na(first_pheno_time),
    has_benzo_window = !is.na(first_benzo_time),
    mixed_window = has_pheno_window & has_benzo_window,
    same_time = mixed_window & first_pheno_time == first_benzo_time,
    index_time = case_when(
      has_pheno_window | has_benzo_window ~ pmin(first_pheno_time, first_benzo_time, na.rm = TRUE),
      TRUE ~ as.POSIXct(NA)
    ),
    treatment_firstdrug = case_when(
      same_time ~ NA_integer_,
      has_pheno_window & (!has_benzo_window | first_pheno_time < first_benzo_time) ~ 1L,
      has_benzo_window & (!has_pheno_window | first_benzo_time < first_pheno_time) ~ 0L,
      TRUE ~ NA_integer_
    ),
    treatment_monotherapy = case_when(
      has_pheno_window & !has_benzo_window ~ 1L,
      !has_pheno_window & has_benzo_window ~ 0L,
      TRUE ~ NA_integer_
    )
  )

# pull triage vitals from mimic-ed
mimic_ed_dir <- locate_mimic_ed_dir(data_dir)

edstays_ed <- read_auto_table(mimic_ed_dir, "edstays") %>%
  transmute(
    hadm_id = as.integer(hadm_id),
    stay_id = as.integer(stay_id),
    intime = as.POSIXct(intime)
  )

triage <- read_auto_table(mimic_ed_dir, "triage") %>%
  transmute(
    stay_id = as.integer(stay_id),
    triage_hr = as.numeric(heartrate),
    triage_sbp = as.numeric(sbp),
    triage_dbp = as.numeric(dbp)
  )

# only keep admits that actually got into the med window
hadm_keep <- timing_ds %>%
  filter(!is.na(index_time)) %>%
  pull(hadm_id) %>%
  unique()

# pick the first ed stay tied to the admit
ed_index <- edstays_ed %>%
  filter(hadm_id %in% hadm_keep) %>%
  group_by(hadm_id) %>%
  arrange(intime, stay_id) %>%
  slice_head(n = 1) %>%
  ungroup()

diag_count <- diag %>%
  group_by(hadm_id) %>%
  summarise(num_diagnoses = n(), .groups = "drop")

# this is the main pre-model dataset before treatment splits
analysis_base <- timing_ds %>%
  left_join(ed_index %>% select(hadm_id, stay_id), by = "hadm_id") %>%
  left_join(triage, by = "stay_id") %>%
  left_join(diag_count, by = "hadm_id") %>%
  mutate(
    ed_heartrate = triage_hr,
    ed_sbp = triage_sbp,
    ed_dbp = triage_dbp
  ) %>%
  drop_na(los_days, gender, anchor_age, num_diagnoses, ed_heartrate, ed_sbp, ed_dbp)

complexity_cutoffs <- quantile(
  analysis_base$num_diagnoses,
  probs = c(1 / 3, 2 / 3),
  na.rm = TRUE,
  type = 1
)
complexity_low_upper <- as.integer(complexity_cutoffs[[1]])
complexity_mid_upper <- as.integer(complexity_cutoffs[[2]])

# just save the cutpoints as readable text for the paper
complexity_cutoffs_note_text <- paste0(
  "with low defined as ", complexity_low_upper, " diagnoses or fewer, ",
  "medium as ", complexity_low_upper + 1, "--", complexity_mid_upper, " diagnoses, ",
  "and high as ", complexity_mid_upper + 1, " diagnoses or more"
)

# subgroup labels used later in the paper
analysis_base <- analysis_base %>%
  mutate(
    age_group = case_when(
      anchor_age < 40 ~ "18-39",
      anchor_age < 60 ~ "40-59",
      TRUE ~ "60+"
    ),
    diag_group = case_when(
      num_diagnoses <= complexity_low_upper ~ "Low",
      num_diagnoses <= complexity_mid_upper ~ "Medium",
      TRUE ~ "High"
    ),
    hr_group = case_when(
      ed_heartrate >= 100 ~ "100 or higher",
      TRUE ~ "Below 100"
    ),
    sbp_group = case_when(
      ed_sbp >= sbp_threshold ~ paste0(sbp_threshold, " or higher"),
      TRUE ~ paste0("Below ", sbp_threshold)
    ),
    dbp_group = case_when(
      ed_dbp >= dbp_threshold ~ paste0(dbp_threshold, " or higher"),
      TRUE ~ paste0("Below ", dbp_threshold)
    )
  ) %>%
  mutate(
    # lock the subgroup order so tables/plots stay stable
    age_group = factor(age_group, levels = c("18-39", "40-59", "60+")),
    diag_group = factor(diag_group, levels = c("Low", "Medium", "High")),
    hr_group = factor(hr_group, levels = c("Below 100", "100 or higher")),
    sbp_group = factor(
      sbp_group,
      levels = c(paste0("Below ", sbp_threshold), paste0(sbp_threshold, " or higher"))
    ),
    dbp_group = factor(
      dbp_group,
      levels = c(paste0("Below ", dbp_threshold), paste0(dbp_threshold, " or higher"))
    ),
    insurance = as.factor(insurance),
    gender = as.factor(gender)
  )

# this is the main analysis cohort in the paper
primary_ds <- analysis_base %>%
  filter(!is.na(treatment_firstdrug)) %>%
  mutate(treatment = treatment_firstdrug)

# stricter cohort for the sensitivity check
monotherapy_ds <- analysis_base %>%
  filter(!is.na(treatment_monotherapy), !same_time) %>%
  mutate(treatment = treatment_monotherapy)

primary_covars <- c(
  "anchor_age", "gender", "num_diagnoses", "insurance",
  "ed_heartrate", "ed_sbp", "ed_dbp"
)

# everything the next script needs
analysis_inputs <- list(
  # thresholds and window defs
  config = list(
    trt_window_hours = trt_window_hours,
    sbp_threshold = sbp_threshold,
    dbp_threshold = dbp_threshold
  ),
  # for the heterogeneity caption
  complexity = list(
    low_upper = complexity_low_upper,
    mid_upper = complexity_mid_upper,
    note_text = complexity_cutoffs_note_text
  ),
  # handy cohort counts
  counts = list(
    aws_ed_n = nrow(cohort0),
    qualifying_med_n = sum(!is.na(timing_ds$index_time)),
    firstdrug_n = sum(!is.na(timing_ds$treatment_firstdrug)),
    monotherapy_n = sum(!is.na(timing_ds$treatment_monotherapy))
  ),
  # model inputs
  primary_covars = primary_covars,
  primary_ds = primary_ds,
  monotherapy_ds = monotherapy_ds
)

# save one object so the next script stays simple
saveRDS(analysis_inputs, output_path)

cat("Saved analysis inputs to:", output_path, "\n")
cat("AWS ED cohort N =", analysis_inputs$counts$aws_ed_n, "\n")
cat("Admissions with any qualifying AWS medication in 12h =", analysis_inputs$counts$qualifying_med_n, "\n")
cat("Primary first-drug cohort (excluding ties) =", analysis_inputs$counts$firstdrug_n, "\n")
cat("Strict monotherapy cohort =", analysis_inputs$counts$monotherapy_n, "\n")
