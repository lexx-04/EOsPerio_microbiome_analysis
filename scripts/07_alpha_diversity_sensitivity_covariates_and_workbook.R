#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(purrr)
  library(vegan)
  library(lme4)
  library(lmerTest)
  library(emmeans)
})

group_levels <- c("H2O", "CSEO", "CHX")
time_levels <- c("baseline", "week2")
taxonomic_levels <- c("phylum", "genus", "species")
alpha_indices <- c("Shannon", "Simpson")
expected_subject_counts <- c(H2O = 9L, CSEO = 8L, CHX = 10L)
expected_sample_counts <- c(H2O = 18L, CSEO = 16L, CHX = 20L)

find_repo_root <- function(start_dir = getwd()) {
  current <- normalizePath(start_dir, winslash = "/", mustWork = TRUE)
  repeat {
    marker <- file.path(current, "scripts", "01_alpha_diversity_longitudinal_nofilters.R")
    if (file.exists(marker)) {
      return(current)
    }
    parent <- dirname(current)
    if (identical(parent, current)) {
      stop(
        "Repository root not found. Could not locate scripts/01_alpha_diversity_longitudinal_nofilters.R.",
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
    mutate(across(where(is.character), stringr::str_trim))
}

clean_sample_id <- function(x) {
  x <- as.character(x)
  x <- stringr::str_trim(x)
  stringr::str_replace(x, "^X(?=\\d)", "")
}

standardize_group <- function(x, label = "group") {
  cleaned <- stringr::str_to_upper(stringr::str_trim(as.character(x)))
  cleaned <- stringr::str_replace_all(cleaned, "\\s+", "")
  cleaned <- dplyr::case_when(
    cleaned %in% c("H2O", "H20", "WATER") ~ "H2O",
    cleaned == "CSEO" ~ "CSEO",
    cleaned == "CHX" ~ "CHX",
    cleaned %in% c("", "NA") ~ NA_character_,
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

standardize_time <- function(x, label = "time") {
  cleaned <- stringr::str_to_lower(stringr::str_trim(as.character(x)))
  cleaned <- stringr::str_replace_all(cleaned, "\\s+|_|-", "")
  cleaned <- dplyr::case_when(
    cleaned %in% c("baseline", "base", "t0", "0", "1") ~ "baseline",
    cleaned %in% c("week2", "wk2", "w2", "2weeks", "twoweeks", "2") ~ "week2",
    cleaned %in% c("", "na") ~ NA_character_,
    TRUE ~ cleaned
  )
  unexpected <- sort(unique(cleaned[!is.na(cleaned) & !(cleaned %in% time_levels)]))
  if (length(unexpected) > 0) {
    stop(
      "Unexpected ", label, " values after standardization: ",
      paste(unexpected, collapse = ", "),
      call. = FALSE
    )
  }
  factor(cleaned, levels = time_levels)
}

standardize_stage <- function(x) {
  cleaned <- stringr::str_to_upper(stringr::str_trim(as.character(x)))
  cleaned <- stringr::str_replace_all(cleaned, "PERIODONTITIS|STAGE|[[:punct:]]|\\s+", "")
  cleaned <- dplyr::case_when(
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
  cleaned <- stringr::str_to_upper(stringr::str_trim(as.character(x)))
  cleaned <- stringr::str_replace_all(cleaned, "GRADE|[[:punct:]]|\\s+", "")
  cleaned <- dplyr::case_when(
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
  text <- stringr::str_trim(as.character(x))
  text <- ifelse(stringr::str_detect(text, ",") & !stringr::str_detect(text, "\\."), stringr::str_replace(text, ",", "."), text)
  readr::parse_number(text, na = c("", "NA", "NaN"))
}

standardize_nicotine <- function(x) {
  cleaned <- stringr::str_to_upper(stringr::str_trim(as.character(x)))
  cleaned <- dplyr::case_when(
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
      subject_id = stringr::str_trim(as.character(subject_id)),
      group = standardize_group(group, "baseline covariate group"),
      periodontitis_stage = standardize_stage(periodontitis_stage),
      periodontitis_grade = standardize_grade(periodontitis_grade),
      current_nicotine_use = standardize_nicotine(current_nicotine_use),
      across(all_of(numeric_covariates), parse_numeric_column)
    )
}

rename_first_match <- function(data, candidates, target) {
  hits <- candidates[candidates %in% names(data)]
  if (length(hits) == 0) {
    return(data)
  }
  names(data)[names(data) == hits[1]] <- target
  data
}

standardize_metadata <- function(metadata) {
  metadata <- metadata %>%
    rename_first_match(c("#NAME", "SampleID", "sample", "sample_id"), "sample_id") %>%
    rename_first_match(c("SubjectID", "subject", "subject_id"), "subject_id") %>%
    rename_first_match(c("Group", "group"), "group") %>%
    rename_first_match(c("Time", "time", "Timepoint", "timepoint"), "time")

  check_required_columns(metadata, c("sample_id", "subject_id", "group", "time"), "Metadata")

  metadata %>%
    trim_character_columns() %>%
    mutate(
      sample_id = clean_sample_id(sample_id),
      subject_id = as.character(subject_id),
      group = standardize_group(group, "metadata group"),
      time = standardize_time(time, "metadata time")
    )
}

read_abundance_table <- function(path) {
  abundance <- readr::read_csv(path, show_col_types = FALSE)
  if (ncol(abundance) < 2) {
    stop("Abundance table must contain a feature column and sample columns: ", path, call. = FALSE)
  }
  names(abundance)[1] <- "feature"
  names(abundance)[-1] <- clean_sample_id(names(abundance)[-1])
  abundance$feature <- stringr::str_trim(as.character(abundance$feature))

  abundance_matrix <- abundance %>%
    select(-feature) %>%
    mutate(across(everything(), parse_numeric_column)) %>%
    as.data.frame()

  if (any(is.na(abundance_matrix))) {
    stop("Abundance table contains non-numeric or missing abundance values after parsing: ", path, call. = FALSE)
  }
  if (any(as.matrix(abundance_matrix) < 0)) {
    stop("Abundance table contains negative abundance values: ", path, call. = FALSE)
  }

  rownames(abundance_matrix) <- abundance$feature
  as.matrix(abundance_matrix)
}

calculate_alpha_diversity <- function(level, abundance_path, metadata) {
  abundance <- read_abundance_table(abundance_path)
  sample_ids <- intersect(colnames(abundance), metadata$sample_id)
  if (length(sample_ids) == 0) {
    stop("No overlapping sample IDs between metadata and abundance table: ", abundance_path, call. = FALSE)
  }

  abundance <- abundance[, sample_ids, drop = FALSE]
  counts_by_sample <- t(abundance)
  shannon <- vegan::diversity(counts_by_sample, index = "shannon")
  simpson <- vegan::diversity(counts_by_sample, index = "simpson")
  reads_total <- colSums(abundance)

  tibble(
    level = level,
    sample_id = names(shannon),
    reads_total = as.numeric(reads_total[names(shannon)]),
    reads_filtered = as.numeric(reads_total[names(shannon)]),
    Shannon = as.numeric(shannon),
    Simpson = as.numeric(simpson)
  ) %>%
    left_join(metadata %>% select(sample_id, subject_id, group, time), by = "sample_id") %>%
    select(level, sample_id, subject_id, group, time, reads_total, reads_filtered, Shannon, Simpson)
}

read_precomputed_alpha_tables <- function(paths) {
  required <- c("sample_id", "subject_id", "group", "time", "reads_total", "Shannon", "Simpson")
  purrr::imap_dfr(paths, function(path, level) {
    data <- readr::read_tsv(path, show_col_types = FALSE) %>%
      trim_character_columns()
    check_required_columns(data, required, paste("Precomputed alpha table", path))

    data %>%
      mutate(
        level = level,
        sample_id = clean_sample_id(sample_id),
        subject_id = as.character(subject_id),
        group = standardize_group(group, paste(level, "alpha group")),
        time = standardize_time(time, paste(level, "alpha time")),
        reads_total = parse_numeric_column(reads_total),
        reads_filtered = if ("reads_filtered" %in% names(.)) parse_numeric_column(reads_filtered) else reads_total,
        Shannon = parse_numeric_column(Shannon),
        Simpson = parse_numeric_column(Simpson)
      ) %>%
      select(level, sample_id, subject_id, group, time, reads_total, reads_filtered, Shannon, Simpson)
  })
}

build_alpha_dataset <- function() {
  precomputed_paths <- c(
    phylum = "results/tables/alpha_per_sample_phylum.tsv",
    genus = "results/tables/alpha_per_sample_genus.tsv",
    species = "results/tables/alpha_per_sample_species.tsv"
  )

  if (all(file.exists(precomputed_paths))) {
    return(list(
      data = read_precomputed_alpha_tables(precomputed_paths),
      paths = unname(precomputed_paths),
      source = "precomputed per-sample alpha tables",
      samples_before_metadata_join = sum(vapply(precomputed_paths, function(path) nrow(readr::read_tsv(path, show_col_types = FALSE)), integer(1))),
      samples_after_metadata_join = sum(vapply(precomputed_paths, function(path) nrow(readr::read_tsv(path, show_col_types = FALSE)), integer(1)))
    ))
  }

  metadata_path <- "data/metadata.csv"
  abundance_paths <- c(
    phylum = "data/phylum_abundance.csv",
    genus = "data/genus_abundance.csv",
    species = "data/species_abundance.csv"
  )
  missing <- c(metadata_path, unname(abundance_paths))[!file.exists(c(metadata_path, unname(abundance_paths)))]
  if (length(missing) > 0) {
    stop("Alpha-diversity input files not found: ", paste(missing, collapse = ", "), call. = FALSE)
  }

  metadata <- readr::read_csv(metadata_path, show_col_types = FALSE) %>%
    standardize_metadata()

  alpha_data <- purrr::imap_dfr(abundance_paths, calculate_alpha_diversity, metadata = metadata)

  list(
    data = alpha_data,
    paths = c(metadata_path, unname(abundance_paths)),
    source = "metadata and abundance tables",
    samples_before_metadata_join = sum(vapply(abundance_paths, function(path) ncol(read_abundance_table(path)), integer(1))),
    samples_after_metadata_join = nrow(alpha_data)
  )
}

model_scale_for_index <- function(index) {
  if (index == "Shannon") {
    "Shannon"
  } else {
    "logit(Simpson)"
  }
}

fdr_scope_label <- "Within taxonomic level, alpha index, and model: BH adjustment across CSEO vs H2O and CHX vs H2O"
contrast_method_label <- "Named emmeans difference-in-differences contrasts: treatment week2-baseline change versus H2O week2-baseline change"

empty_alpha_contrast_rows <- function(endpoint, model_spec, n_subjects, n_samples,
                                      model_formula, model_status, note) {
  tibble(
    level = endpoint$level,
    index = endpoint$index,
    model_id = model_spec$model_id,
    adjustment_covariate = model_spec$adjustment_covariate,
    adjustment_label = model_spec$adjustment_label,
    contrast = c("CSEO vs H2O", "CHX vs H2O"),
    estimate_difference_in_change_vs_h2o = NA_real_,
    SE = NA_real_,
    df = NA_real_,
    conf_low_95 = NA_real_,
    conf_high_95 = NA_real_,
    p_value = NA_real_,
    q_value = NA_real_,
    unadjusted_estimate = NA_real_,
    estimate_change_from_unadjusted = NA_real_,
    percent_change_from_unadjusted = NA_real_,
    n_subjects = n_subjects,
    n_samples = n_samples,
    model_formula = model_formula,
    contrast_method = contrast_method_label,
    fdr_scope = fdr_scope_label,
    model_scale = model_scale_for_index(endpoint$index),
    model_status = model_status,
    note = note
  )
}

make_named_did_vector <- function(grid_labels, weights) {
  missing_labels <- setdiff(names(weights), grid_labels)
  if (length(missing_labels) > 0) {
    stop("Expected emmeans grid labels missing: ", paste(missing_labels, collapse = ", "), call. = FALSE)
  }
  contrast_vector <- numeric(length(grid_labels))
  names(contrast_vector) <- grid_labels
  contrast_vector[names(weights)] <- unname(weights)
  unname(contrast_vector)
}

extract_alpha_group_time_contrasts <- function(fit, endpoint, model_spec, n_subjects, n_samples,
                                               model_formula, notes) {
  emm <- emmeans::emmeans(fit, ~ group * time, lmer.df = "satterthwaite")
  emm_grid <- as.data.frame(emm)
  grid_labels <- paste(as.character(emm_grid$group), as.character(emm_grid$time), sep = "_")

  contrast_vectors <- list(
    CSEO_vs_H2O = make_named_did_vector(
      grid_labels,
      c(H2O_baseline = 1, H2O_week2 = -1, CSEO_baseline = -1, CSEO_week2 = 1)
    ),
    CHX_vs_H2O = make_named_did_vector(
      grid_labels,
      c(H2O_baseline = 1, H2O_week2 = -1, CHX_baseline = -1, CHX_week2 = 1)
    )
  )

  contrast_summary <- emmeans::contrast(emm, contrast_vectors) %>%
    summary(infer = TRUE) %>%
    as.data.frame()

  lower_col <- intersect(c("lower.CL", "asymp.LCL"), names(contrast_summary))[1]
  upper_col <- intersect(c("upper.CL", "asymp.UCL"), names(contrast_summary))[1]
  p_col <- intersect(c("p.value", "p_value"), names(contrast_summary))[1]
  if (any(is.na(c(lower_col, upper_col, p_col)))) {
    stop("Could not identify confidence interval or p-value columns in emmeans contrast summary.", call. = FALSE)
  }

  contrast_summary %>%
    as_tibble() %>%
    transmute(
      level = endpoint$level,
      index = endpoint$index,
      model_id = model_spec$model_id,
      adjustment_covariate = model_spec$adjustment_covariate,
      adjustment_label = model_spec$adjustment_label,
      contrast = recode(contrast, CSEO_vs_H2O = "CSEO vs H2O", CHX_vs_H2O = "CHX vs H2O"),
      estimate_difference_in_change_vs_h2o = estimate,
      SE = SE,
      df = df,
      conf_low_95 = .data[[lower_col]],
      conf_high_95 = .data[[upper_col]],
      p_value = .data[[p_col]],
      q_value = NA_real_,
      unadjusted_estimate = NA_real_,
      estimate_change_from_unadjusted = NA_real_,
      percent_change_from_unadjusted = NA_real_,
      n_subjects = n_subjects,
      n_samples = n_samples,
      model_formula = model_formula,
      contrast_method = contrast_method_label,
      fdr_scope = fdr_scope_label,
      model_scale = model_scale_for_index(endpoint$index),
      model_status = "ok",
      note = paste(unique(notes), collapse = "; ")
    )
}

fit_alpha_sensitivity_model <- function(data, endpoint, model_spec) {
  endpoint_data <- data %>%
    filter(level == endpoint$level) %>%
    mutate(
      alpha_value = if (endpoint$index == "Shannon") Shannon else Simpson_logit
    )

  model_vars <- c("alpha_value", "group", "time", "subject_id", "log_total_reads")
  if (!is.na(model_spec$adjustment_covariate)) {
    model_vars <- c(model_vars, model_spec$adjustment_covariate)
  }

  model_data <- endpoint_data[complete.cases(endpoint_data[, model_vars, drop = FALSE]), , drop = FALSE]
  n_subjects <- length(unique(model_data$subject_id))
  n_samples <- nrow(model_data)
  notes <- character(0)
  if (n_subjects < 27L || n_samples < 54L) {
    notes <- c(notes, paste0("Model used ", n_subjects, " subjects and ", n_samples, " samples because of missing data."))
  }

  model_formula <- if (is.na(model_spec$adjustment_covariate)) {
    "alpha_value ~ group * time + log_total_reads + (1 | subject_id)"
  } else {
    paste("alpha_value ~ group * time + log_total_reads +", model_spec$adjustment_covariate, "+ (1 | subject_id)")
  }

  fit_warnings <- character(0)
  fit <- tryCatch(
    withCallingHandlers(
      lmerTest::lmer(as.formula(model_formula), data = model_data, REML = FALSE),
      warning = function(warning) {
        fit_warnings <<- c(fit_warnings, conditionMessage(warning))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(error) error
  )

  if (inherits(fit, "error")) {
    return(empty_alpha_contrast_rows(
      endpoint = endpoint,
      model_spec = model_spec,
      n_subjects = n_subjects,
      n_samples = n_samples,
      model_formula = model_formula,
      model_status = "failed",
      note = conditionMessage(fit)
    ))
  }

  notes <- c(notes, fit_warnings)
  if (lme4::isSingular(fit, tol = 1e-4)) {
    notes <- c(notes, "Model fit is singular.")
  }

  extract_alpha_group_time_contrasts(
    fit = fit,
    endpoint = endpoint,
    model_spec = model_spec,
    n_subjects = n_subjects,
    n_samples = n_samples,
    model_formula = model_formula,
    notes = notes
  )
}

add_fdr_and_unadjusted_comparison <- function(model_results, unadjusted_lookup = NULL) {
  model_results <- model_results %>%
    group_by(level, index, model_id) %>%
    mutate(q_value = p.adjust(p_value, method = "BH")) %>%
    ungroup()

  if (is.null(unadjusted_lookup)) {
    unadjusted_lookup <- model_results %>%
      filter(model_id == "unadjusted") %>%
      mutate(key = paste(level, index, contrast, sep = "|")) %>%
      select(key, estimate_difference_in_change_vs_h2o) %>%
      tibble::deframe()
  }

  model_results %>%
    mutate(
      key = paste(level, index, contrast, sep = "|"),
      unadjusted_estimate = unname(unadjusted_lookup[key]),
      estimate_change_from_unadjusted = estimate_difference_in_change_vs_h2o - unadjusted_estimate,
      percent_change_from_unadjusted = if_else(
        is.finite(unadjusted_estimate) & !is.na(unadjusted_estimate) & unadjusted_estimate != 0,
        100 * estimate_change_from_unadjusted / abs(unadjusted_estimate),
        NA_real_
      )
    ) %>%
    select(-key)
}

format_ci <- function(low, high) {
  ifelse(
    is.na(low) | is.na(high),
    NA_character_,
    paste0(formatC(low, format = "f", digits = 4), " to ", formatC(high, format = "f", digits = 4))
  )
}

make_alpha_compact_table <- function(model_results) {
  model_results %>%
    mutate(
      contrast_prefix = if_else(contrast == "CSEO vs H2O", "CSEO", "CHX"),
      ci_95 = format_ci(conf_low_95, conf_high_95)
    ) %>%
    select(
      level, index, model_scale, adjustment_label, n_subjects, n_samples,
      contrast_prefix, estimate_difference_in_change_vs_h2o, ci_95, p_value,
      q_value
    ) %>%
    pivot_wider(
      names_from = contrast_prefix,
      values_from = c(
        estimate_difference_in_change_vs_h2o, ci_95, p_value,
        q_value
      ),
      names_glue = "{contrast_prefix}_{.value}"
    ) %>%
    rename(
      CSEO_estimate = CSEO_estimate_difference_in_change_vs_h2o,
      CSEO_ci_95 = CSEO_ci_95,
      CSEO_p_value = CSEO_p_value,
      CSEO_q_value = CSEO_q_value,
      CHX_estimate = CHX_estimate_difference_in_change_vs_h2o,
      CHX_ci_95 = CHX_ci_95,
      CHX_p_value = CHX_p_value,
      CHX_q_value = CHX_q_value
    ) %>%
    select(
      level, index, model_scale, adjustment_label, n_subjects, n_samples,
      CSEO_estimate, CSEO_ci_95, CSEO_p_value, CSEO_q_value,
      CHX_estimate, CHX_ci_95, CHX_p_value, CHX_q_value
    )
}

prepare_bray_workbook_sheet <- function(bray_compact) {
  required <- c(
    "adjustment_label", "n",
    "CSEO_estimate", "CSEO_ci_95", "CSEO_p_value", "CSEO_q_value",
    "CHX_estimate", "CHX_ci_95", "CHX_p_value", "CHX_q_value"
  )
  check_required_columns(bray_compact, required, "Bray-Curtis compact table")
  bray_compact %>%
    select(all_of(required))
}

write_combined_workbook <- function(path, bray_compact, alpha_compact) {
  bray_sheet <- prepare_bray_workbook_sheet(bray_compact)

  if (requireNamespace("openxlsx", quietly = TRUE)) {
    workbook <- openxlsx::createWorkbook()
    openxlsx::addWorksheet(workbook, "Primary_BrayCurtis")
    openxlsx::writeData(workbook, "Primary_BrayCurtis", bray_sheet)
    openxlsx::freezePane(workbook, "Primary_BrayCurtis", firstRow = TRUE)
    openxlsx::addWorksheet(workbook, "Alpha_diversity")
    openxlsx::writeData(workbook, "Alpha_diversity", alpha_compact)
    openxlsx::freezePane(workbook, "Alpha_diversity", firstRow = TRUE)
    openxlsx::saveWorkbook(workbook, path, overwrite = TRUE)
    return("openxlsx")
  }

  if (requireNamespace("writexl", quietly = TRUE)) {
    writexl::write_xlsx(
      list(
        Primary_BrayCurtis = bray_sheet,
        Alpha_diversity = alpha_compact
      ),
      path = path
    )
    return("writexl")
  }

  stop(
    "openxlsx or writexl is required to create the Excel workbook. TSV outputs were written, but the workbook was not created.",
    call. = FALSE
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

covariate_candidates <- c(
  "data/baseline_clinical_covariates.csv",
  "baseline_clinical_covariates.csv",
  "data/EOsPerio_baseline_clinical_covariates.csv",
  "EOsPerio_baseline_clinical_covariates.csv"
)
covariate_path <- resolve_input_path(covariate_candidates)

bray_compact_path <- resolve_input_path(
  "results/tables/sensitivity_primary_bray_change_single_covariate_compact.tsv",
  "Bray-Curtis sensitivity output not found. Run Rscript scripts/06_primary_bray_change_sensitivity_covariates.R first."
)

primary_alpha_validation_path <- resolve_input_path(
  "results/tables/alpha_DiD_q_values_umbrella.tsv",
  "Primary alpha-diversity output not found. Run Rscript scripts/01_alpha_diversity_longitudinal_nofilters.R first."
)

output_models_path <- "results/tables/sensitivity_alpha_diversity_single_covariate_models.tsv"
output_compact_path <- "results/tables/sensitivity_alpha_diversity_single_covariate_compact.tsv"
output_dataset_path <- "results/tables/sensitivity_alpha_diversity_analysis_dataset.tsv"
output_validation_path <- "results/tables/sensitivity_alpha_unadjusted_validation_against_primary.tsv"
output_workbook_path <- "results/tables/Supplementary_Table_baseline_covariate_sensitivity.xlsx"
output_log_path <- "results/logs/run_summary_sensitivity_alpha_diversity_and_workbook.txt"

required_covariate_columns <- c(
  "subject_id", "group", "age_years", "sex", "smoking_status",
  "current_nicotine_use", "periodontitis_stage", "periodontitis_grade",
  "bop_pct", "mean_ppd_mm", "mean_cal_mm", "plaque_index_pct"
)

primary_alpha_q <- readr::read_tsv(primary_alpha_validation_path, show_col_types = FALSE) %>%
  trim_character_columns()
check_required_columns(primary_alpha_q, c("level", "metric", "contrast", "q_value"), "Primary alpha-diversity DiD table")

primary_alpha_validation_values <- primary_alpha_q %>%
  transmute(
    level = stringr::str_to_lower(level),
    index = metric,
    contrast = recode(contrast, CSEO_vs_H2O = "CSEO vs H2O", CHX_vs_H2O = "CHX vs H2O"),
    primary_q = as.numeric(q_value),
    primary_p = if ("p_value" %in% names(primary_alpha_q)) as.numeric(p_value) else NA_real_
  ) %>%
  filter(
    level %in% taxonomic_levels,
    index %in% alpha_indices,
    contrast %in% c("CSEO vs H2O", "CHX vs H2O")
  )

if (nrow(primary_alpha_validation_values) != 12L) {
  stop(
    "Primary alpha-diversity validation source must contain 12 level/index/contrast rows after filtering; observed ",
    nrow(primary_alpha_validation_values),
    ".",
    call. = FALSE
  )
}

alpha_build <- build_alpha_dataset()
alpha_raw <- alpha_build$data

required_alpha_columns <- c("level", "sample_id", "subject_id", "group", "time", "reads_total", "Shannon", "Simpson")
check_required_columns(alpha_raw, required_alpha_columns, "Alpha-diversity analysis input")

covariates_raw <- readr::read_csv(covariate_path, show_col_types = FALSE)
check_required_columns(covariates_raw, required_covariate_columns, "Baseline covariate table")
covariates <- standardize_covariates(covariates_raw)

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

alpha_joined <- alpha_raw %>%
  mutate(
    level = factor(level, levels = taxonomic_levels),
    group_alpha = group,
    reads_total = as.numeric(reads_total),
    reads_filtered = as.numeric(reads_filtered),
    Shannon = as.numeric(Shannon),
    Simpson = as.numeric(Simpson),
    log_total_reads = log(reads_total),
    Simpson_logit = qlogis(pmin(pmax(Simpson, 1e-6), 1 - 1e-6))
  ) %>%
  left_join(
    covariates %>% rename(group_covariate = group),
    by = "subject_id"
  )

missing_covariates <- alpha_joined %>%
  filter(is.na(group_covariate)) %>%
  distinct(subject_id) %>%
  pull(subject_id)
if (length(missing_covariates) > 0) {
  stop(
    "Missing baseline covariates for subject_id values: ",
    paste(missing_covariates, collapse = ", "),
    call. = FALSE
  )
}

group_mismatches <- alpha_joined %>%
  filter(as.character(group_alpha) != as.character(group_covariate)) %>%
  distinct(subject_id, group_alpha, group_covariate) %>%
  transmute(
    subject_id,
    alpha_group = as.character(group_alpha),
    covariate_group = as.character(group_covariate)
  )
if (nrow(group_mismatches) > 0) {
  mismatch_text <- paste(
    paste0(
      group_mismatches$subject_id,
      " (alpha: ", group_mismatches$alpha_group,
      "; covariates: ", group_mismatches$covariate_group, ")"
    ),
    collapse = ", "
  )
  stop("Group mismatch after joining covariates: ", mismatch_text, call. = FALSE)
}

analysis_dataset <- alpha_joined %>%
  mutate(
    group = factor(as.character(group_alpha), levels = group_levels),
    time = factor(as.character(time), levels = time_levels),
    sex = factor(sex),
    current_nicotine_use = factor(current_nicotine_use, levels = c(0, 1), labels = c("No", "Yes")),
    stage_iv = factor(ifelse(periodontitis_stage == "IV", "IV", "III"), levels = c("III", "IV")),
    grade_c = factor(ifelse(periodontitis_grade == "C", "C", "B"), levels = c("B", "C"))
  ) %>%
  select(
    level, sample_id, subject_id, group, time, reads_total, reads_filtered,
    log_total_reads, Shannon, Simpson, Simpson_logit,
    age_years, sex, smoking_status, current_nicotine_use, periodontitis_stage,
    periodontitis_grade, stage_iv, grade_c, bop_pct, mean_ppd_mm, mean_cal_mm,
    plaque_index_pct
  ) %>%
  arrange(level, group, subject_id, time)

if (any(!is.finite(analysis_dataset$log_total_reads))) {
  stop("Non-finite log_total_reads values detected in the alpha analysis dataset.", call. = FALSE)
}

per_level_counts <- analysis_dataset %>%
  group_by(level) %>%
  summarise(
    n_samples = n(),
    n_subjects = n_distinct(subject_id),
    .groups = "drop"
  )
bad_levels <- per_level_counts %>%
  filter(n_samples != 54L | n_subjects != 27L)
if (nrow(bad_levels) > 0) {
  observed <- paste0(bad_levels$level, ": ", bad_levels$n_samples, " samples, ", bad_levels$n_subjects, " subjects", collapse = "; ")
  stop("Unexpected alpha analysis dataset counts by level: ", observed, call. = FALSE)
}

sample_level_dataset <- analysis_dataset %>%
  distinct(sample_id, subject_id, group, time)
subject_counts <- sample_level_dataset %>%
  distinct(subject_id, group) %>%
  count(group, name = "n_subjects") %>%
  arrange(group)
sample_counts <- sample_level_dataset %>%
  count(group, name = "n_samples") %>%
  arrange(group)
time_counts <- sample_level_dataset %>%
  count(time, name = "n_samples") %>%
  arrange(time)

observed_subject_counts <- setNames(subject_counts$n_subjects, as.character(subject_counts$group))[names(expected_subject_counts)]
observed_sample_counts <- setNames(sample_counts$n_samples, as.character(sample_counts$group))[names(expected_sample_counts)]
if (
  nrow(sample_level_dataset) != 54L ||
    length(unique(sample_level_dataset$subject_id)) != 27L ||
    any(as.integer(observed_subject_counts) != as.integer(expected_subject_counts)) ||
    any(as.integer(observed_sample_counts) != as.integer(expected_sample_counts))
) {
  observed_subject_text <- paste(names(observed_subject_counts), as.integer(observed_subject_counts), sep = " n = ", collapse = ", ")
  observed_sample_text <- paste(names(observed_sample_counts), as.integer(observed_sample_counts), sep = " n = ", collapse = ", ")
  stop(
    "Unexpected final paired alpha-diversity analysis dataset counts. Observed unique samples = ",
    nrow(sample_level_dataset), "; unique subjects = ", length(unique(sample_level_dataset$subject_id)),
    "; subject counts: ", observed_subject_text,
    "; sample counts: ", observed_sample_text,
    ". Expected 54 samples from 27 paired participants: H2O n = 9 participants, 18 samples; CSEO n = 8 participants, 16 samples; CHX n = 10 participants, 20 samples.",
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

endpoints <- tidyr::expand_grid(level = taxonomic_levels, index = alpha_indices)

unadjusted_results <- endpoints %>%
  split(seq_len(nrow(.))) %>%
  map_dfr(~ fit_alpha_sensitivity_model(analysis_dataset, .x, model_specs[1, ])) %>%
  add_fdr_and_unadjusted_comparison()

unadjusted_estimates <- unadjusted_results %>%
  mutate(unadjusted_key = paste(level, index, contrast, sep = "|")) %>%
  select(unadjusted_key, estimate_difference_in_change_vs_h2o) %>%
  tibble::deframe()

validation_table <- primary_alpha_validation_values %>%
  left_join(
    unadjusted_results %>%
      select(level, index, contrast, observed_q = q_value, observed_p = p_value),
    by = c("level", "index", "contrast")
  ) %>%
  mutate(
    absolute_difference = abs(observed_q - primary_q),
    tolerance = 0.005,
    validation_pass = is.finite(absolute_difference) & absolute_difference <= tolerance
  )

validation_passed <- all(validation_table$validation_pass)
validation_path <- output_validation_path

readr::write_tsv(analysis_dataset, output_dataset_path)
readr::write_tsv(unadjusted_results, output_models_path)
readr::write_tsv(validation_table, validation_path)

subject_counts_text <- paste(as.character(subject_counts$group), subject_counts$n_subjects, sep = " n = ", collapse = ", ")
sample_counts_text <- paste(as.character(sample_counts$group), sample_counts$n_samples, sep = " n = ", collapse = ", ")
time_counts_text <- paste(as.character(time_counts$time), time_counts$n_samples, sep = " n = ", collapse = ", ")

build_log_lines <- function(validation_passed, validation_path, notes, workbook_writer = NA_character_) {
  output_lines <- if (validation_passed) {
    c(
      paste0("Output file: ", output_models_path),
      paste0("Output file: ", output_compact_path),
      paste0("Output file: ", output_dataset_path),
      paste0("Output file: ", validation_path),
      paste0("Output file: ", output_workbook_path),
      paste0("Output file: ", output_log_path)
    )
  } else {
    c(
      paste0("Output file: ", output_models_path),
      paste0("Output file: ", output_dataset_path),
      paste0("Output file: ", validation_path),
      paste0("Output file: ", output_log_path),
      paste0("Workbook not written because validation failed: ", output_workbook_path)
    )
  }

  c(
    "Sensitivity analysis: validated alpha-diversity single-covariate models and combined workbook",
    paste0("Run started: ", format(run_start, "%Y-%m-%d %H:%M:%S %Z")),
    paste0("Run completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
    paste0("Repository root used: ", repo_root),
    paste0("Baseline covariate input path: ", covariate_path),
    paste0("Primary alpha validation source path: ", primary_alpha_validation_path),
    paste0("Alpha input source: ", alpha_build$source),
    paste0("Alpha input data paths used: ", paste(alpha_build$paths, collapse = "; ")),
    paste0("Bray-Curtis sensitivity input path: ", bray_compact_path),
    "Alpha-diversity calculation method: primary per-sample alpha-diversity tables generated by scripts/01_alpha_diversity_longitudinal_nofilters.R",
    "Simpson definition and transformation: vegan::diversity(index = 'simpson'), modeled as logit(Simpson) to match scripts/01_alpha_diversity_longitudinal_nofilters.R",
    "Model formula used: alpha_value ~ group * time + log_total_reads + optional single baseline covariate + (1 | subject_id), REML = FALSE",
    paste0("Contrast extraction method: ", contrast_method_label),
    paste0("FDR adjustment scope: ", fdr_scope_label),
    paste0("Number of alpha level-sample rows before metadata join: ", alpha_build$samples_before_metadata_join),
    paste0("Number of alpha level-sample rows after metadata join: ", alpha_build$samples_after_metadata_join),
    paste0("Number of alpha level-sample rows after covariate join: ", nrow(analysis_dataset)),
    paste0("Number of unique alpha samples after covariate join: ", nrow(sample_level_dataset)),
    paste0("Number of subjects after covariate join: ", length(unique(sample_level_dataset$subject_id))),
    paste0("Group counts by subject: ", subject_counts_text),
    paste0("Group counts by sample: ", sample_counts_text),
    paste0("Timepoint counts: ", time_counts_text),
    paste0("Taxonomic levels analysed: ", paste(taxonomic_levels, collapse = "; ")),
    paste0("Alpha indices analysed: ", paste(alpha_indices, collapse = "; ")),
    paste0("Covariates tested: ", paste(model_specs$adjustment_label[-1], collapse = "; ")),
    paste0("Validation table path: ", validation_path),
    paste0("Validation passed: ", validation_passed),
    paste0("Models fitted: ", paste(model_specs$model_id, collapse = "; ")),
    if (!is.na(workbook_writer)) paste0("Workbook writer: ", workbook_writer) else "Workbook writer: not run",
    output_lines,
    "Warnings or notes:",
    if (length(notes) > 0) paste0("- ", notes) else "- none"
  )
}

if (!validation_passed) {
  validation_notes <- validation_table %>%
    filter(!validation_pass) %>%
    transmute(
      line = paste0(
        level, " ", index, " ", contrast,
        ": observed q=", signif(observed_q, 6),
        ", primary q=", signif(primary_q, 6),
        ", difference=", signif(absolute_difference, 6)
      )
    ) %>%
    pull(line)

  write_log(
    output_log_path,
    build_log_lines(FALSE, validation_path, c("Unadjusted alpha validation failed.", validation_notes)),
    capture.output(sessionInfo())
  )
  stop(
    "Unadjusted alpha validation failed. See ",
    validation_path,
    " for observed versus primary q values.",
    call. = FALSE
  )
}

adjusted_results <- endpoints %>%
  split(seq_len(nrow(.))) %>%
  map_dfr(function(endpoint) {
    model_specs[-1, ] %>%
      split(seq_len(nrow(.))) %>%
      map_dfr(~ fit_alpha_sensitivity_model(analysis_dataset, endpoint, .x))
  }) %>%
  add_fdr_and_unadjusted_comparison(unadjusted_estimates)

model_results <- bind_rows(unadjusted_results, adjusted_results)

if (nrow(model_results) != 120L) {
  stop("Internal error: expected 120 alpha model result rows but produced ", nrow(model_results), ".", call. = FALSE)
}

alpha_compact <- make_alpha_compact_table(model_results)
if (nrow(alpha_compact) != 60L) {
  stop("Internal error: expected 60 alpha compact result rows but produced ", nrow(alpha_compact), ".", call. = FALSE)
}

bray_compact <- readr::read_tsv(bray_compact_path, show_col_types = FALSE)

readr::write_tsv(model_results, output_models_path)
readr::write_tsv(alpha_compact, output_compact_path)
workbook_writer <- write_combined_workbook(output_workbook_path, bray_compact, alpha_compact)

notes <- model_results %>%
  filter(!is.na(note), note != "") %>%
  distinct(level, index, model_id, note) %>%
  mutate(line = paste0(level, " ", index, " ", model_id, ": ", note)) %>%
  pull(line)

write_log(output_log_path, build_log_lines(TRUE, validation_path, notes, workbook_writer), capture.output(sessionInfo()))

message("Alpha-diversity sensitivity analysis complete.")
message("Wrote: ", output_models_path)
message("Wrote: ", output_compact_path)
message("Wrote: ", output_dataset_path)
message("Wrote: ", output_workbook_path)
message("Wrote: ", output_log_path)
