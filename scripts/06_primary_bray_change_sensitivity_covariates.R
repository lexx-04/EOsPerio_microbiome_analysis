#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(purrr)
})

group_levels <- c("H2O", "CSEO", "CHX")
expected_counts <- c(H2O = 9L, CSEO = 8L, CHX = 10L)

find_repo_root <- function(start_dir = getwd()) {
  current <- normalizePath(start_dir, winslash = "/", mustWork = TRUE)
  repeat {
    marker <- file.path(current, "scripts", "02_beta_diversity_bray_longitudinal.R")
    if (file.exists(marker)) {
      return(current)
    }
    parent <- dirname(current)
    if (identical(parent, current)) {
      stop(
        "Repository root not found. Could not locate scripts/02_beta_diversity_bray_longitudinal.R.",
        call. = FALSE
      )
    }
    current <- parent
  }
}

resolve_input_path <- function(candidates, missing_message = NULL) {
  for (path in candidates) {
    if (file.exists(path)) {
      return(path)
    }
  }
  if (!is.null(missing_message)) {
    stop(missing_message, call. = FALSE)
  }
  stop(
    "Baseline clinical covariate CSV not found. Attempted paths: ",
    paste(candidates, collapse = ", "),
    call. = FALSE
  )
}

check_required_columns <- function(data, required, label) {
  missing <- setdiff(required, names(data))
  if (length(missing) > 0) {
    stop(
      label, " is missing required columns: ",
      paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
}

trim_character_columns <- function(data) {
  data %>%
    mutate(across(where(is.character), str_trim))
}

standardize_group <- function(x, label = "group") {
  cleaned <- str_to_upper(str_trim(as.character(x)))
  cleaned <- str_replace_all(cleaned, "\\s+", "")
  cleaned <- case_when(
    cleaned %in% c("H2O", "H20", "WATER") ~ "H2O",
    cleaned == "CSEO" ~ "CSEO",
    cleaned == "CHX" ~ "CHX",
    TRUE ~ cleaned
  )
  unexpected <- sort(unique(cleaned[!is.na(cleaned) & !(cleaned %in% group_levels)]))
  if (length(unexpected) > 0) {
    stop(
      "Unexpected ", label, " values after standardization: ",
      paste(unexpected, collapse = ", "),
      call. = FALSE
    )
  }
  factor(cleaned, levels = group_levels)
}

standardize_stage <- function(x) {
  cleaned <- str_to_upper(str_trim(as.character(x)))
  cleaned <- str_replace_all(cleaned, "PERIODONTITIS|STAGE|[[:punct:]]|\\s+", "")
  cleaned <- case_when(
    cleaned %in% c("III", "3") ~ "III",
    cleaned %in% c("IV", "4") ~ "IV",
    cleaned %in% c("", "NA") ~ NA_character_,
    TRUE ~ cleaned
  )
  unexpected <- sort(unique(cleaned[!is.na(cleaned) & !(cleaned %in% c("III", "IV"))]))
  if (length(unexpected) > 0) {
    stop(
      "Unexpected periodontitis_stage values after standardization: ",
      paste(unexpected, collapse = ", "),
      call. = FALSE
    )
  }
  cleaned
}

standardize_grade <- function(x) {
  cleaned <- str_to_upper(str_trim(as.character(x)))
  cleaned <- str_replace_all(cleaned, "GRADE|[[:punct:]]|\\s+", "")
  cleaned <- case_when(
    cleaned %in% c("B", "C") ~ cleaned,
    cleaned %in% c("", "NA") ~ NA_character_,
    TRUE ~ cleaned
  )
  unexpected <- sort(unique(cleaned[!is.na(cleaned) & !(cleaned %in% c("B", "C"))]))
  if (length(unexpected) > 0) {
    stop(
      "Unexpected periodontitis_grade values after standardization: ",
      paste(unexpected, collapse = ", "),
      call. = FALSE
    )
  }
  cleaned
}

parse_numeric_column <- function(x) {
  text <- str_trim(as.character(x))
  text <- ifelse(str_detect(text, ",") & !str_detect(text, "\\."), str_replace(text, ",", "."), text)
  readr::parse_number(text, na = c("", "NA", "NaN"))
}

standardize_nicotine <- function(x) {
  cleaned <- str_to_upper(str_trim(as.character(x)))
  cleaned <- case_when(
    cleaned %in% c("0", "NO", "N", "FALSE") ~ "0",
    cleaned %in% c("1", "YES", "Y", "TRUE") ~ "1",
    cleaned %in% c("", "NA") ~ NA_character_,
    TRUE ~ cleaned
  )
  unexpected <- sort(unique(cleaned[!is.na(cleaned) & !(cleaned %in% c("0", "1"))]))
  if (length(unexpected) > 0) {
    stop(
      "Unexpected current_nicotine_use values after standardization: ",
      paste(unexpected, collapse = ", "),
      call. = FALSE
    )
  }
  as.integer(cleaned)
}

standardize_covariates <- function(covariates) {
  numeric_covariates <- c("age_years", "bop_pct", "mean_ppd_mm", "mean_cal_mm", "plaque_index_pct")

  covariates %>%
    trim_character_columns() %>%
    mutate(
      subject_id = str_trim(as.character(subject_id)),
      group = standardize_group(group, "baseline covariate group"),
      periodontitis_stage = standardize_stage(periodontitis_stage),
      periodontitis_grade = standardize_grade(periodontitis_grade),
      current_nicotine_use = standardize_nicotine(current_nicotine_use),
      across(all_of(numeric_covariates), parse_numeric_column)
    )
}

empty_contrast_rows <- function(model_spec, n, residual_df, r_squared, model_formula,
                                model_status, note, unadjusted_estimates) {
  contrast_map <- tibble(
    contrast = c("CSEO vs H2O", "CHX vs H2O"),
    coefficient_name = c("groupCSEO", "groupCHX")
  )

  contrast_map %>%
    mutate(
      model_id = model_spec$model_id,
      adjustment_covariate = model_spec$adjustment_covariate,
      adjustment_label = model_spec$adjustment_label,
      estimate_difference_vs_h2o = NA_real_,
      conf_low_95 = NA_real_,
      conf_high_95 = NA_real_,
      p_value = NA_real_,
      q_value_within_model = NA_real_,
      unadjusted_estimate = unname(unadjusted_estimates[coefficient_name]),
      estimate_change_from_unadjusted = NA_real_,
      percent_change_from_unadjusted = NA_real_,
      n = n,
      residual_df = residual_df,
      r_squared = r_squared,
      model_formula = model_formula,
      model_status = model_status,
      note = note
    ) %>%
    select(
      model_id, adjustment_covariate, adjustment_label, contrast, coefficient_name,
      estimate_difference_vs_h2o, conf_low_95, conf_high_95, p_value,
      q_value_within_model, unadjusted_estimate, estimate_change_from_unadjusted,
      percent_change_from_unadjusted, n, residual_df, r_squared, model_formula,
      model_status, note
    )
}

extract_group_contrasts <- function(fit, model_spec, n, model_formula, notes, unadjusted_estimates) {
  coefficient_summary <- summary(fit)$coefficients
  coefficient_values <- coef(fit)
  conf_intervals <- tryCatch(
    confint(fit),
    error = function(error) {
      notes <<- c(notes, paste0("confint failed: ", conditionMessage(error)))
      NULL
    }
  )

  contrast_map <- tibble(
    contrast = c("CSEO vs H2O", "CHX vs H2O"),
    coefficient_name = c("groupCSEO", "groupCHX")
  )

  rows <- contrast_map %>%
    rowwise() %>%
    mutate(
      estimate_difference_vs_h2o = if (coefficient_name %in% names(coefficient_values)) {
        unname(coefficient_values[coefficient_name])
      } else {
        NA_real_
      },
      conf_low_95 = if (!is.null(conf_intervals) && coefficient_name %in% rownames(conf_intervals)) {
        conf_intervals[coefficient_name, 1]
      } else {
        NA_real_
      },
      conf_high_95 = if (!is.null(conf_intervals) && coefficient_name %in% rownames(conf_intervals)) {
        conf_intervals[coefficient_name, 2]
      } else {
        NA_real_
      },
      p_value = if (coefficient_name %in% rownames(coefficient_summary)) {
        coefficient_summary[coefficient_name, "Pr(>|t|)"]
      } else {
        NA_real_
      }
    ) %>%
    ungroup()

  singular_coefficients <- rows %>%
    filter(!is.finite(estimate_difference_vs_h2o) | is.na(p_value)) %>%
    pull(coefficient_name)
  if (length(singular_coefficients) > 0) {
    notes <- c(
      notes,
      paste0(
        "Non-estimable or singular group coefficient(s): ",
        paste(singular_coefficients, collapse = ", ")
      )
    )
  }

  rows <- rows %>%
    mutate(
      q_value_within_model = p.adjust(p_value, method = "BH"),
      unadjusted_estimate = unname(unadjusted_estimates[coefficient_name]),
      estimate_change_from_unadjusted = estimate_difference_vs_h2o - unadjusted_estimate,
      percent_change_from_unadjusted = if_else(
        is.finite(unadjusted_estimate) & !is.na(unadjusted_estimate) & unadjusted_estimate != 0,
        100 * estimate_change_from_unadjusted / abs(unadjusted_estimate),
        NA_real_
      ),
      model_id = model_spec$model_id,
      adjustment_covariate = model_spec$adjustment_covariate,
      adjustment_label = model_spec$adjustment_label,
      n = n,
      residual_df = fit$df.residual,
      r_squared = summary(fit)$r.squared,
      model_formula = model_formula,
      model_status = "ok",
      note = paste(unique(notes), collapse = "; ")
    ) %>%
    select(
      model_id, adjustment_covariate, adjustment_label, contrast, coefficient_name,
      estimate_difference_vs_h2o, conf_low_95, conf_high_95, p_value,
      q_value_within_model, unadjusted_estimate, estimate_change_from_unadjusted,
      percent_change_from_unadjusted, n, residual_df, r_squared, model_formula,
      model_status, note
    )

  rows
}

fit_sensitivity_model <- function(data, model_spec, unadjusted_estimates) {
  model_vars <- c("bray_change", "group")
  if (!is.na(model_spec$adjustment_covariate)) {
    model_vars <- c(model_vars, model_spec$adjustment_covariate)
  }

  complete_rows <- complete.cases(data[, model_vars, drop = FALSE])
  model_data <- data[complete_rows, , drop = FALSE]
  n_model <- nrow(model_data)
  notes <- character(0)
  if (n_model < 27L) {
    notes <- c(notes, paste0("Model used ", n_model, " subjects because of missing data."))
  }

  model_formula <- if (is.na(model_spec$adjustment_covariate)) {
    "bray_change ~ group"
  } else {
    paste("bray_change ~ group +", model_spec$adjustment_covariate)
  }

  fit_warnings <- character(0)
  fit <- tryCatch(
    withCallingHandlers(
      lm(as.formula(model_formula), data = model_data),
      warning = function(warning) {
        fit_warnings <<- c(fit_warnings, conditionMessage(warning))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(error) error
  )

  if (inherits(fit, "error")) {
    return(empty_contrast_rows(
      model_spec = model_spec,
      n = n_model,
      residual_df = NA_real_,
      r_squared = NA_real_,
      model_formula = model_formula,
      model_status = "failed",
      note = conditionMessage(fit),
      unadjusted_estimates = unadjusted_estimates
    ))
  }

  notes <- c(notes, fit_warnings)
  extract_group_contrasts(
    fit = fit,
    model_spec = model_spec,
    n = n_model,
    model_formula = model_formula,
    notes = notes,
    unadjusted_estimates = unadjusted_estimates
  )
}

format_ci <- function(low, high) {
  ifelse(
    is.na(low) | is.na(high),
    NA_character_,
    paste0(formatC(low, format = "f", digits = 4), " to ", formatC(high, format = "f", digits = 4))
  )
}

make_compact_table <- function(model_results) {
  model_results %>%
    mutate(
      contrast_prefix = if_else(coefficient_name == "groupCSEO", "CSEO", "CHX"),
      ci_95 = format_ci(conf_low_95, conf_high_95)
    ) %>%
    select(
      model_id, adjustment_label, n, contrast_prefix, estimate_difference_vs_h2o,
      ci_95, p_value, q_value_within_model, percent_change_from_unadjusted,
      model_status, note
    ) %>%
    pivot_wider(
      names_from = contrast_prefix,
      values_from = c(
        estimate_difference_vs_h2o, ci_95, p_value, q_value_within_model,
        percent_change_from_unadjusted
      ),
      names_glue = "{contrast_prefix}_{.value}"
    ) %>%
    rename(
      CSEO_estimate = CSEO_estimate_difference_vs_h2o,
      CSEO_ci_95 = CSEO_ci_95,
      CSEO_p_value = CSEO_p_value,
      CSEO_q_value = CSEO_q_value_within_model,
      CSEO_percent_change_from_unadjusted = CSEO_percent_change_from_unadjusted,
      CHX_estimate = CHX_estimate_difference_vs_h2o,
      CHX_ci_95 = CHX_ci_95,
      CHX_p_value = CHX_p_value,
      CHX_q_value = CHX_q_value_within_model,
      CHX_percent_change_from_unadjusted = CHX_percent_change_from_unadjusted
    ) %>%
    select(
      model_id, adjustment_label, n,
      CSEO_estimate, CSEO_ci_95, CSEO_p_value, CSEO_q_value,
      CSEO_percent_change_from_unadjusted,
      CHX_estimate, CHX_ci_95, CHX_p_value, CHX_q_value,
      CHX_percent_change_from_unadjusted,
      model_status, note
    )
}

write_log <- function(path, lines, session_info) {
  cat(paste(lines, collapse = "\n"), "\n\n", file = path)
  cat("sessionInfo()\n", file = path, append = TRUE)
  cat(paste(session_info, collapse = "\n"), "\n", file = path, append = TRUE)
}

run_start <- Sys.time()
repo_root <- find_repo_root()
setwd(repo_root)

dir.create(file.path("results", "tables"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path("results", "logs"), showWarnings = FALSE, recursive = TRUE)

primary_path <- resolve_input_path(
  "results/tables/beta_change_magnitude_umbrella_per_subject.tsv",
  "Primary beta-diversity output not found. Run Rscript scripts/02_beta_diversity_bray_longitudinal.R first."
)

covariate_candidates <- c(
  "data/baseline_clinical_covariates.csv",
  "baseline_clinical_covariates.csv",
  "data/EOsPerio_baseline_clinical_covariates.csv",
  "EOsPerio_baseline_clinical_covariates.csv"
)
covariate_path <- resolve_input_path(covariate_candidates)

output_models_path <- "results/tables/sensitivity_primary_bray_change_single_covariate_models.tsv"
output_dataset_path <- "results/tables/sensitivity_primary_bray_change_analysis_dataset.tsv"
output_compact_path <- "results/tables/sensitivity_primary_bray_change_single_covariate_compact.tsv"
output_log_path <- "results/logs/run_summary_sensitivity_primary_bray_change.txt"

required_beta_columns <- c("subject_id", "group", "level", "bray_change")
required_covariate_columns <- c(
  "subject_id", "group", "age_years", "sex", "smoking_status",
  "current_nicotine_use", "periodontitis_stage", "periodontitis_grade",
  "bop_pct", "mean_ppd_mm", "mean_cal_mm", "plaque_index_pct"
)

beta_raw <- readr::read_tsv(primary_path, show_col_types = FALSE) %>%
  trim_character_columns()
check_required_columns(beta_raw, required_beta_columns, "Primary beta-diversity table")

beta_species <- beta_raw %>%
  mutate(
    subject_id = str_trim(as.character(subject_id)),
    group = standardize_group(group, "primary Bray-Curtis group"),
    level = str_trim(as.character(level)),
    bray_change = as.numeric(bray_change)
  ) %>%
  filter(level == "species")

covariates_raw <- readr::read_csv(covariate_path, show_col_types = FALSE)
check_required_columns(covariates_raw, required_covariate_columns, "Baseline covariate table")

covariates <- covariates_raw %>%
  standardize_covariates()

duplicated_ids <- covariates %>%
  count(subject_id, name = "n") %>%
  filter(n > 1) %>%
  pull(subject_id)
if (length(duplicated_ids) > 0) {
  stop(
    "Duplicate subject_id values in baseline covariate CSV: ",
    paste(duplicated_ids, collapse = ", "),
    call. = FALSE
  )
}

joined <- beta_species %>%
  rename(group_bray = group) %>%
  left_join(
    covariates %>% rename(group_covariate = group),
    by = "subject_id"
  )

missing_covariates <- joined %>%
  filter(is.na(group_covariate)) %>%
  pull(subject_id)
if (length(missing_covariates) > 0) {
  stop(
    "Missing baseline covariates for subject_id values: ",
    paste(missing_covariates, collapse = ", "),
    call. = FALSE
  )
}

group_mismatches <- joined %>%
  filter(as.character(group_bray) != as.character(group_covariate)) %>%
  transmute(
    subject_id,
    bray_group = as.character(group_bray),
    covariate_group = as.character(group_covariate)
  )
if (nrow(group_mismatches) > 0) {
  mismatch_text <- paste(
    paste0(
      group_mismatches$subject_id,
      " (Bray-Curtis: ", group_mismatches$bray_group,
      "; covariates: ", group_mismatches$covariate_group, ")"
    ),
    collapse = ", "
  )
  stop("Group mismatch after joining covariates: ", mismatch_text, call. = FALSE)
}

analysis_dataset <- joined %>%
  mutate(
    group = factor(as.character(group_bray), levels = group_levels),
    sex = factor(sex),
    current_nicotine_use = factor(current_nicotine_use, levels = c(0, 1), labels = c("No", "Yes")),
    stage_iv = factor(ifelse(periodontitis_stage == "IV", "IV", "III"), levels = c("III", "IV")),
    grade_c = factor(ifelse(periodontitis_grade == "C", "C", "B"), levels = c("B", "C"))
  ) %>%
  select(
    subject_id, group, level, bray_change, any_of(c("sample_baseline", "sample_week2")),
    age_years, sex, smoking_status, current_nicotine_use, periodontitis_stage,
    periodontitis_grade, stage_iv, grade_c, bop_pct, mean_ppd_mm, mean_cal_mm,
    plaque_index_pct
  ) %>%
  arrange(group, subject_id)

observed_counts <- table(analysis_dataset$group)
observed_counts <- observed_counts[names(expected_counts)]
if (nrow(analysis_dataset) != 27L || any(as.integer(observed_counts) != as.integer(expected_counts))) {
  observed_text <- paste(names(observed_counts), as.integer(observed_counts), sep = " n = ", collapse = ", ")
  stop(
    "Unexpected final analysis dataset size or group counts. Observed total n = ",
    nrow(analysis_dataset),
    "; ", observed_text,
    ". Expected total n = 27; H2O n = 9, CSEO n = 8, CHX n = 10.",
    call. = FALSE
  )
}

model_specs <- tibble(
  model_id = c(
    "unadjusted",
    "adjusted_age_years",
    "adjusted_sex",
    "adjusted_current_nicotine_use",
    "adjusted_stage_iv",
    "adjusted_grade_c",
    "adjusted_bop_pct",
    "adjusted_mean_ppd_mm",
    "adjusted_mean_cal_mm",
    "adjusted_plaque_index_pct"
  ),
  adjustment_covariate = c(
    NA_character_,
    "age_years",
    "sex",
    "current_nicotine_use",
    "stage_iv",
    "grade_c",
    "bop_pct",
    "mean_ppd_mm",
    "mean_cal_mm",
    "plaque_index_pct"
  ),
  adjustment_label = c(
    "Unadjusted",
    "Age",
    "Sex",
    "Current nicotine use",
    "Stage IV vs III",
    "Grade C vs B",
    "Bleeding on probing (%)",
    "Mean PPD (mm)",
    "Mean CAL (mm)",
    "Plaque index (%)"
  )
)

empty_unadjusted <- c(groupCSEO = NA_real_, groupCHX = NA_real_)
unadjusted_results <- fit_sensitivity_model(analysis_dataset, model_specs[1, ], empty_unadjusted)
unadjusted_estimates <- unadjusted_results %>%
  select(coefficient_name, estimate_difference_vs_h2o) %>%
  deframe()

if (!all(c("groupCSEO", "groupCHX") %in% names(unadjusted_estimates))) {
  unadjusted_estimates <- empty_unadjusted
}

model_results <- model_specs %>%
  split(seq_len(nrow(.))) %>%
  map_dfr(~ fit_sensitivity_model(analysis_dataset, .x, unadjusted_estimates))

if (nrow(model_results) != 20L) {
  stop("Internal error: expected 20 model result rows but produced ", nrow(model_results), ".", call. = FALSE)
}

compact_results <- make_compact_table(model_results)

readr::write_tsv(model_results, output_models_path)
readr::write_tsv(analysis_dataset, output_dataset_path)
readr::write_tsv(compact_results, output_compact_path)

notes <- model_results %>%
  filter(!is.na(note), note != "") %>%
  distinct(model_id, note) %>%
  mutate(line = paste0(model_id, ": ", note)) %>%
  pull(line)

log_lines <- c(
  "Sensitivity analysis: primary species-level Bray-Curtis change",
  paste0("Run started: ", format(run_start, "%Y-%m-%d %H:%M:%S %Z")),
  paste0("Run completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  paste0("Repository root used: ", repo_root),
  paste0("Primary Bray-Curtis input path: ", primary_path),
  paste0("Baseline covariate input path: ", covariate_path),
  paste0("Number of rows in Bray-Curtis input: ", nrow(beta_raw)),
  paste0("Number of species-level rows: ", nrow(beta_species)),
  paste0("Number of rows after joining covariates: ", nrow(analysis_dataset)),
  paste0(
    "Group counts after joining: ",
    paste(names(observed_counts), as.integer(observed_counts), sep = " n = ", collapse = ", ")
  ),
  paste0(
    "Covariates tested: ",
    paste(model_specs$adjustment_label[-1], collapse = "; ")
  ),
  paste0("Models fitted: ", paste(model_specs$model_id, collapse = "; ")),
  paste0("Output file: ", output_models_path),
  paste0("Output file: ", output_dataset_path),
  paste0("Output file: ", output_compact_path),
  paste0("Output file: ", output_log_path),
  "Warnings or notes:",
  if (length(notes) > 0) paste0("- ", notes) else "- none"
)

write_log(output_log_path, log_lines, capture.output(sessionInfo()))

message("Sensitivity analysis complete.")
message("Wrote: ", output_models_path)
message("Wrote: ", output_dataset_path)
message("Wrote: ", output_compact_path)
message("Wrote: ", output_log_path)
