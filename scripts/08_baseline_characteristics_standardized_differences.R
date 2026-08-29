#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(stringr)
  library(tibble)
  library(purrr)
})

group_levels <- c("H2O", "CSEO", "CHX")
expected_group_counts <- c(H2O = 9L, CSEO = 8L, CHX = 10L)

required_columns <- c(
  "subject_id",
  "group",
  "age_years",
  "sex",
  "smoking_status",
  "current_nicotine_use",
  "periodontitis_stage",
  "periodontitis_grade",
  "bop_pct",
  "mean_ppd_mm",
  "mean_cal_mm",
  "plaque_index_pct"
)

find_repo_root <- function(start_dir = getwd()) {
  current <- normalizePath(start_dir, winslash = "/", mustWork = TRUE)

  repeat {
    marker <- file.path(
      current,
      "scripts",
      "00_run_all_manuscript_figures.R"
    )

    if (file.exists(marker)) {
      return(current)
    }

    parent <- dirname(current)
    if (identical(parent, current)) {
      stop(
        "Cannot find scripts/00_run_all_manuscript_figures.R above ",
        normalizePath(start_dir, winslash = "/", mustWork = TRUE),
        ".",
        call. = FALSE
      )
    }
    current <- parent
  }
}

resolve_input_path <- function(candidates) {
  for (candidate in candidates) {
    if (file.exists(candidate)) {
      return(candidate)
    }
  }

  stop(
    paste0(
      "Cannot find the baseline covariate CSV. Checked:\n- ",
      paste(candidates, collapse = "\n- ")
    ),
    call. = FALSE
  )
}

check_required_columns <- function(data, required) {
  missing_columns <- setdiff(required, names(data))
  if (length(missing_columns) > 0L) {
    stop(
      "Baseline covariate table is missing required columns: ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }
}

trim_character_columns <- function(data) {
  data %>%
    mutate(across(where(is.character), str_trim))
}

standardize_group <- function(x) {
  cleaned <- str_to_upper(str_trim(as.character(x)))
  cleaned <- str_replace_all(cleaned, "\\s+", "")
  cleaned <- case_when(
    cleaned %in% c("H2O", "H20", "WATER") ~ "H2O",
    cleaned == "CSEO" ~ "CSEO",
    cleaned == "CHX" ~ "CHX",
    cleaned %in% c("", "NA") ~ NA_character_,
    TRUE ~ cleaned
  )

  unexpected <- sort(unique(cleaned[
    !is.na(cleaned) & !(cleaned %in% group_levels)
  ]))
  if (length(unexpected) > 0L) {
    stop(
      "Unexpected group values after recoding: ",
      paste(unexpected, collapse = ", "),
      call. = FALSE
    )
  }

  factor(cleaned, levels = group_levels)
}

standardize_sex <- function(x) {
  cleaned <- str_to_lower(str_trim(as.character(x)))
  cleaned <- case_when(
    cleaned %in% c("female", "f", "woman", "women") ~ "female",
    cleaned %in% c("male", "m", "man", "men") ~ "male",
    cleaned %in% c("", "na") ~ NA_character_,
    TRUE ~ cleaned
  )

  unexpected <- sort(unique(cleaned[
    !is.na(cleaned) & !(cleaned %in% c("female", "male"))
  ]))
  if (length(unexpected) > 0L) {
    stop(
      "Unexpected sex values after recoding: ",
      paste(unexpected, collapse = ", "),
      call. = FALSE
    )
  }

  cleaned
}

standardize_nicotine <- function(x) {
  cleaned <- str_to_upper(str_trim(as.character(x)))
  cleaned <- case_when(
    cleaned %in% c("0", "NO", "N", "FALSE") ~ "0",
    cleaned %in% c("1", "YES", "Y", "TRUE") ~ "1",
    cleaned %in% c("", "NA") ~ NA_character_,
    TRUE ~ cleaned
  )

  unexpected <- sort(unique(cleaned[
    !is.na(cleaned) & !(cleaned %in% c("0", "1"))
  ]))
  if (length(unexpected) > 0L) {
    stop(
      "Unexpected current_nicotine_use values after recoding: ",
      paste(unexpected, collapse = ", "),
      call. = FALSE
    )
  }

  as.integer(cleaned)
}

standardize_stage <- function(x) {
  cleaned <- str_to_upper(str_trim(as.character(x)))
  cleaned <- str_replace_all(
    cleaned,
    "PERIODONTITIS|STAGE|[[:punct:]]|\\s+",
    ""
  )
  cleaned <- case_when(
    cleaned %in% c("III", "3") ~ "III",
    cleaned %in% c("IV", "4") ~ "IV",
    cleaned %in% c("", "NA") ~ NA_character_,
    TRUE ~ cleaned
  )

  unexpected <- sort(unique(cleaned[
    !is.na(cleaned) & !(cleaned %in% c("III", "IV"))
  ]))
  if (length(unexpected) > 0L) {
    stop(
      "Unexpected periodontitis_stage values after recoding: ",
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

  unexpected <- sort(unique(cleaned[
    !is.na(cleaned) & !(cleaned %in% c("B", "C"))
  ]))
  if (length(unexpected) > 0L) {
    stop(
      "Unexpected periodontitis_grade values after recoding: ",
      paste(unexpected, collapse = ", "),
      call. = FALSE
    )
  }

  cleaned
}

parse_numeric_column <- function(x) {
  text <- str_trim(as.character(x))
  text <- ifelse(
    str_detect(text, fixed(",")) & !str_detect(text, fixed(".")),
    str_replace(text, fixed(","), "."),
    text
  )
  suppressWarnings(readr::parse_double(text, na = c("", "NA", "NaN")))
}

recoding_log_line <- function(label, raw, standardized) {
  raw_text <- str_trim(as.character(raw))
  standardized_text <- as.character(standardized)
  changed <- !is.na(raw_text) & !is.na(standardized_text) &
    raw_text != standardized_text

  if (!any(changed)) {
    return(paste0(label, ": no changes."))
  }

  changes <- tibble(
    original = raw_text[changed],
    standardized = standardized_text[changed]
  ) %>%
    count(original, standardized, name = "n") %>%
    arrange(original, standardized)

  mapping <- paste0(
    changes$original,
    " -> ",
    changes$standardized,
    " (n = ",
    changes$n,
    ")"
  )

  paste0(
    label,
    ": ",
    sum(changes$n),
    " changed; ",
    paste(mapping, collapse = "; "),
    "."
  )
}

validate_range <- function(x, lower = -Inf, upper = Inf, label) {
  if (any(!is.finite(x))) {
    stop(label, " contains a missing or non-finite value.", call. = FALSE)
  }
  if (any(x < lower | x > upper)) {
    stop(
      label,
      " contains values outside the permitted range [",
      lower,
      ", ",
      upper,
      "].",
      call. = FALSE
    )
  }
}

compute_smd <- function(x1, x0, variable_type) {
  if (variable_type == "continuous") {
    mean1 <- mean(x1)
    mean0 <- mean(x0)
    sd1 <- stats::sd(x1)
    sd0 <- stats::sd(x0)
    denominator <- sqrt((sd1^2 + sd0^2) / 2)
    formula_used <- "(mean1 - mean0) / sqrt((SD1^2 + SD0^2) / 2)"
  } else {
    mean1 <- mean(x1)
    mean0 <- mean(x0)
    sd1 <- NA_real_
    sd0 <- NA_real_
    denominator <- sqrt(
      (mean1 * (1 - mean1) + mean0 * (1 - mean0)) / 2
    )
    formula_used <- "(p1 - p0) / sqrt((p1(1-p1) + p0(1-p0)) / 2)"
  }

  equal_location <- isTRUE(all.equal(
    mean1,
    mean0,
    tolerance = sqrt(.Machine$double.eps)
  ))

  if (isTRUE(all.equal(
    denominator,
    0,
    tolerance = sqrt(.Machine$double.eps)
  ))) {
    if (equal_location) {
      smd_signed <- 0
      note <- "Both groups have the same constant value; SMD set to 0."
    } else {
      smd_signed <- NA_real_
      note <- "The pooled denominator is 0 but group values differ; SMD is undefined."
    }
  } else {
    smd_signed <- (mean1 - mean0) / denominator
    note <- ""
  }

  list(
    mean1 = mean1,
    mean0 = mean0,
    sd1 = sd1,
    sd0 = sd0,
    denominator = denominator,
    smd_signed = smd_signed,
    smd_absolute = abs(smd_signed),
    formula_used = formula_used,
    note = note
  )
}

compute_smd_row <- function(data, specification, contrast_row) {
  group_1 <- contrast_row$group_1[[1]]
  group_0 <- contrast_row$group_0[[1]]
  variable <- specification$variable[[1]]
  variable_type <- specification$variable_type[[1]]

  x1 <- data[[variable]][as.character(data$group) == group_1]
  x0 <- data[[variable]][as.character(data$group) == group_0]
  result <- compute_smd(x1, x0, variable_type)

  tibble(
    characteristic_order = specification$characteristic_order[[1]],
    characteristic = specification$characteristic[[1]],
    smd_basis = specification$smd_basis[[1]],
    variable_type = variable_type,
    contrast = contrast_row$contrast[[1]],
    group_1 = group_1,
    group_0 = group_0,
    n_group_1 = length(x1),
    n_group_0 = length(x0),
    mean_or_proportion_group_1 = result$mean1,
    mean_or_proportion_group_0 = result$mean0,
    sd_group_1 = result$sd1,
    sd_group_0 = result$sd0,
    smd_denominator = result$denominator,
    smd_signed = result$smd_signed,
    smd_absolute = result$smd_absolute,
    formula_used = result$formula_used,
    note = result$note
  )
}

format_group_summary <- function(data, variable, variable_type, group_name) {
  values <- data[[variable]][as.character(data$group) == group_name]

  if (variable_type == "continuous") {
    return(sprintf("%.1f (%.1f)", mean(values), stats::sd(values)))
  }

  sprintf(
    "%d/%d (%.0f%%)",
    sum(values),
    length(values),
    100 * mean(values)
  )
}

make_compact_row <- function(data, specification, smd_long) {
  characteristic <- specification$characteristic[[1]]
  variable <- specification$variable[[1]]
  variable_type <- specification$variable_type[[1]]
  characteristic_smd <- smd_long %>%
    filter(.data$characteristic == .env$characteristic)

  get_smd <- function(contrast, column) {
    value <- characteristic_smd %>%
      filter(.data$contrast == .env$contrast) %>%
      pull(all_of(.env$column))
    if (length(value) != 1L) {
      stop(
        "Expected one ",
        column,
        " value for ",
        characteristic,
        " / ",
        contrast,
        "; found ",
        length(value),
        ".",
        call. = FALSE
      )
    }
    value
  }

  tibble(
    characteristic = characteristic,
    smd_basis = specification$smd_basis[[1]],
    H2O_summary = format_group_summary(
      data,
      variable,
      variable_type,
      "H2O"
    ),
    CSEO_summary = format_group_summary(
      data,
      variable,
      variable_type,
      "CSEO"
    ),
    CHX_summary = format_group_summary(
      data,
      variable,
      variable_type,
      "CHX"
    ),
    SMD_CSEO_vs_H2O = get_smd("CSEO vs H2O", "smd_signed"),
    abs_SMD_CSEO_vs_H2O = get_smd("CSEO vs H2O", "smd_absolute"),
    SMD_CHX_vs_H2O = get_smd("CHX vs H2O", "smd_signed"),
    abs_SMD_CHX_vs_H2O = get_smd("CHX vs H2O", "smd_absolute"),
    SMD_CHX_vs_CSEO = get_smd("CHX vs CSEO", "smd_signed"),
    abs_SMD_CHX_vs_CSEO = get_smd("CHX vs CSEO", "smd_absolute"),
    max_absolute_SMD = max(characteristic_smd$smd_absolute)
  )
}

format_compact_smd_columns <- function(compact_table) {
  smd_columns <- c(
    "SMD_CSEO_vs_H2O",
    "abs_SMD_CSEO_vs_H2O",
    "SMD_CHX_vs_H2O",
    "abs_SMD_CHX_vs_H2O",
    "SMD_CHX_vs_CSEO",
    "abs_SMD_CHX_vs_CSEO",
    "max_absolute_SMD"
  )

  compact_table %>%
    mutate(across(all_of(smd_columns), ~ sprintf("%.3f", .x)))
}

assert_no_identifier_cells <- function(data, subject_ids, label) {
  values <- unique(str_trim(as.character(unlist(data, use.names = FALSE))))
  matches <- intersect(subject_ids, values)
  if (length(matches) > 0L) {
    stop(
      label,
      " contains participant identifiers.",
      call. = FALSE
    )
  }
}

assert_no_identifier_tokens <- function(lines, subject_ids, label) {
  tokens <- unique(unlist(str_extract_all(
    lines,
    "[[:alnum:]_-]+"
  )))
  matches <- intersect(subject_ids, tokens)
  if (length(matches) > 0L) {
    stop(
      label,
      " contains participant identifiers.",
      call. = FALSE
    )
  }
}

remove_orphan_openxlsx_drawing_relationships <- function(path) {
  if (!requireNamespace("zip", quietly = TRUE)) {
    stop(
      "Package 'zip' is required to repair the openxlsx workbook.",
      call. = FALSE
    )
  }

  extraction_directory <- tempfile("baseline_smd_xlsx_")
  dir.create(extraction_directory, recursive = TRUE)
  on.exit(
    unlink(extraction_directory, recursive = TRUE, force = TRUE),
    add = TRUE
  )

  utils::unzip(path, exdir = extraction_directory)
  drawings_directory <- file.path(extraction_directory, "xl", "drawings")
  relationship_directory <- file.path(
    extraction_directory,
    "xl",
    "worksheets",
    "_rels"
  )

  if (dir.exists(drawings_directory) || !dir.exists(relationship_directory)) {
    return(invisible(0L))
  }

  relationship_files <- list.files(
    relationship_directory,
    pattern = "\\.rels$",
    full.names = TRUE
  )
  relationship_pattern <- paste0(
    "<Relationship Id=\"[^\"]+\" Type=\"",
    "http://schemas\\.openxmlformats\\.org/officeDocument/2006/",
    "relationships/(drawing|vmlDrawing)\" Target=\"[^\"]+\"/>"
  )
  removed_count <- 0L

  for (relationship_file in relationship_files) {
    relationship_xml <- paste(
      readLines(relationship_file, warn = FALSE, encoding = "UTF-8"),
      collapse = ""
    )
    matches <- str_extract_all(
      relationship_xml,
      regex(relationship_pattern)
    )[[1]]
    if (length(matches) > 0L) {
      relationship_xml <- str_replace_all(
        relationship_xml,
        regex(relationship_pattern),
        ""
      )
      writeLines(
        relationship_xml,
        relationship_file,
        useBytes = TRUE
      )
      removed_count <- removed_count + length(matches)
    }
  }

  if (removed_count > 0L) {
    archive_files <- list.files(
      extraction_directory,
      recursive = TRUE,
      all.files = TRUE,
      no.. = TRUE,
      include.dirs = FALSE
    )
    repacked_path <- file.path(
      extraction_directory,
      "baseline_balance_repacked.xlsx"
    )
    zip::zipr(
      zipfile = repacked_path,
      files = archive_files,
      include_directories = FALSE,
      root = extraction_directory,
      mode = "mirror"
    )
    if (!file.copy(repacked_path, path, overwrite = TRUE)) {
      stop(
        "Could not replace the repaired workbook.",
        call. = FALSE
      )
    }
  }

  invisible(removed_count)
}

write_excel_workbook <- function(path, compact_table, formula_notes) {
  if (requireNamespace("openxlsx", quietly = TRUE)) {
    workbook <- openxlsx::createWorkbook()
    openxlsx::addWorksheet(workbook, "Baseline_balance", gridLines = TRUE)
    openxlsx::addWorksheet(workbook, "Formula_notes", gridLines = TRUE)

    header_style <- openxlsx::createStyle(
      textDecoration = "bold",
      border = "bottom",
      borderStyle = "thin",
      wrapText = TRUE,
      valign = "center"
    )
    wrapped_text_style <- openxlsx::createStyle(
      wrapText = TRUE,
      valign = "top"
    )
    smd_number_style <- openxlsx::createStyle(
      numFmt = "0.000",
      halign = "right"
    )

    openxlsx::writeData(
      workbook,
      "Baseline_balance",
      compact_table,
      headerStyle = header_style,
      withFilter = TRUE
    )
    openxlsx::freezePane(workbook, "Baseline_balance", firstRow = TRUE)
    openxlsx::addStyle(
      workbook,
      "Baseline_balance",
      wrapped_text_style,
      rows = 2:(nrow(compact_table) + 1L),
      cols = 1:2,
      gridExpand = TRUE,
      stack = TRUE
    )
    openxlsx::addStyle(
      workbook,
      "Baseline_balance",
      smd_number_style,
      rows = 2:(nrow(compact_table) + 1L),
      cols = 6:12,
      gridExpand = TRUE,
      stack = TRUE
    )
    openxlsx::setColWidths(
      workbook,
      "Baseline_balance",
      cols = 1:12,
      widths = c(28, 34, 16, 16, 16, rep(18, 7))
    )
    openxlsx::setRowHeights(
      workbook,
      "Baseline_balance",
      rows = 1,
      heights = 34
    )

    openxlsx::writeData(
      workbook,
      "Formula_notes",
      formula_notes,
      headerStyle = header_style,
      withFilter = FALSE
    )
    openxlsx::freezePane(workbook, "Formula_notes", firstRow = TRUE)
    openxlsx::addStyle(
      workbook,
      "Formula_notes",
      wrapped_text_style,
      rows = 2:(nrow(formula_notes) + 1L),
      cols = 1:2,
      gridExpand = TRUE,
      stack = TRUE
    )
    openxlsx::setColWidths(
      workbook,
      "Formula_notes",
      cols = 1:2,
      widths = c(28, 88)
    )
    openxlsx::setRowHeights(
      workbook,
      "Formula_notes",
      rows = 1,
      heights = 24
    )
    openxlsx::setRowHeights(
      workbook,
      "Formula_notes",
      rows = 2:(nrow(formula_notes) + 1L),
      heights = 34
    )

    openxlsx::saveWorkbook(workbook, path, overwrite = TRUE)
    remove_orphan_openxlsx_drawing_relationships(path)
    return("openxlsx")
  }

  if (requireNamespace("writexl", quietly = TRUE)) {
    writexl::write_xlsx(
      list(
        Baseline_balance = compact_table,
        Formula_notes = formula_notes
      ),
      path = path
    )
    return("writexl")
  }

  stop(
    "Install openxlsx or writexl to create the Excel workbook. ",
    "The script wrote the two TSV files.",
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

input_candidates <- c(
  "data/baseline_clinical_covariates.csv",
  "baseline_clinical_covariates.csv",
  "data/EOsPerio_baseline_clinical_covariates.csv",
  "EOsPerio_baseline_clinical_covariates.csv"
)
input_path <- resolve_input_path(input_candidates)

output_long_path <- file.path(
  "results", "tables", "baseline_characteristics_smd_pairwise_long.tsv"
)
output_compact_path <- file.path(
  "results", "tables", "baseline_characteristics_smd_compact.tsv"
)
output_workbook_path <- file.path(
  "results", "tables", "Supplementary_Table_baseline_balance_SMD.xlsx"
)
output_log_path <- file.path(
  "results", "logs", "run_summary_baseline_characteristics_smd.txt"
)

baseline_raw <- readr::read_csv(
  input_path,
  col_types = readr::cols(.default = readr::col_character()),
  show_col_types = FALSE,
  progress = FALSE
) %>%
  trim_character_columns()

check_required_columns(baseline_raw, required_columns)
baseline_raw <- baseline_raw %>%
  select(all_of(required_columns))

baseline <- baseline_raw %>%
  mutate(
    subject_id = str_trim(as.character(subject_id)),
    group = standardize_group(group),
    age_years = parse_numeric_column(age_years),
    sex = standardize_sex(sex),
    smoking_status = str_trim(as.character(smoking_status)),
    current_nicotine_use = standardize_nicotine(current_nicotine_use),
    periodontitis_stage = standardize_stage(periodontitis_stage),
    periodontitis_grade = standardize_grade(periodontitis_grade),
    bop_pct = parse_numeric_column(bop_pct),
    mean_ppd_mm = parse_numeric_column(mean_ppd_mm),
    mean_cal_mm = parse_numeric_column(mean_cal_mm),
    plaque_index_pct = parse_numeric_column(plaque_index_pct),
    male = if_else(is.na(sex), NA_integer_, as.integer(sex == "male")),
    current_nicotine = current_nicotine_use,
    stage_iv = if_else(
      is.na(periodontitis_stage),
      NA_integer_,
      as.integer(periodontitis_stage == "IV")
    ),
    grade_c = if_else(
      is.na(periodontitis_grade),
      NA_integer_,
      as.integer(periodontitis_grade == "C")
    )
  )

recoding_lines <- c(
  recoding_log_line(
    "Group",
    baseline_raw$group,
    as.character(baseline$group)
  ),
  recoding_log_line("Sex", baseline_raw$sex, baseline$sex),
  recoding_log_line(
    "Current nicotine use",
    baseline_raw$current_nicotine_use,
    baseline$current_nicotine_use
  ),
  recoding_log_line(
    "Periodontitis stage",
    baseline_raw$periodontitis_stage,
    baseline$periodontitis_stage
  ),
  recoding_log_line(
    "Periodontitis grade",
    baseline_raw$periodontitis_grade,
    baseline$periodontitis_grade
  )
)

blank_id_count <- sum(is.na(baseline$subject_id) | baseline$subject_id == "")
if (blank_id_count > 0L) {
  stop(
    "Blank participant IDs: ",
    blank_id_count,
    ".",
    call. = FALSE
  )
}

duplicate_row_count <- sum(duplicated(baseline$subject_id))
if (duplicate_row_count > 0L) {
  stop(
    "Duplicate participant rows: ",
    duplicate_row_count,
    ".",
    call. = FALSE
  )
}

unique_participant_count <- dplyr::n_distinct(baseline$subject_id)
if (unique_participant_count != 27L || nrow(baseline) != 27L) {
  stop(
    paste0(
      "Expected 27 rows and 27 unique participants; found ",
      nrow(baseline),
      " rows and ",
      unique_participant_count,
      " unique participants."
    ),
    call. = FALSE
  )
}

observed_group_counts <- table(factor(baseline$group, levels = group_levels))
observed_group_counts <- as.integer(observed_group_counts)
names(observed_group_counts) <- group_levels
if (!identical(observed_group_counts, expected_group_counts)) {
  stop(
    paste0(
      "Expected group counts H2O = 9, CSEO = 8, CHX = 10; found ",
      paste(
        names(observed_group_counts),
        observed_group_counts,
        sep = " = ",
        collapse = ", "
      ),
      "."
    ),
    call. = FALSE
  )
}

analysis_variables <- c(
  "age_years",
  "male",
  "current_nicotine",
  "stage_iv",
  "grade_c",
  "bop_pct",
  "mean_ppd_mm",
  "mean_cal_mm",
  "plaque_index_pct"
)
missing_counts <- vapply(
  baseline[analysis_variables],
  function(x) sum(is.na(x)),
  integer(1)
)
if (any(missing_counts > 0L)) {
  missing_text <- paste(
    names(missing_counts)[missing_counts > 0L],
    missing_counts[missing_counts > 0L],
    sep = " = ",
    collapse = ", "
  )
  stop(
    "Missing SMD inputs: ",
    missing_text,
    ".",
    call. = FALSE
  )
}

if (any(is.na(baseline$group))) {
  stop("Group contains missing values.", call. = FALSE)
}
if (any(is.na(baseline$sex))) {
  stop("Sex contains missing values.", call. = FALSE)
}
if (any(is.na(baseline$smoking_status) | baseline$smoking_status == "")) {
  stop(
    "Smoking status contains missing or blank values.",
    call. = FALSE
  )
}

validate_range(baseline$age_years, 18, 60, "Age")
validate_range(baseline$bop_pct, 0, 100, "Bleeding on probing")
validate_range(baseline$plaque_index_pct, 0, 100, "Plaque index")
validate_range(baseline$mean_ppd_mm, 0, Inf, "Mean PPD")
validate_range(baseline$mean_cal_mm, 0, Inf, "Mean CAL")

if (!all(baseline$current_nicotine_use %in% c(0L, 1L))) {
  stop(
    "Current nicotine use must contain only 0 and 1.",
    call. = FALSE
  )
}
if (!all(baseline$periodontitis_stage %in% c("III", "IV"))) {
  stop(
    "Periodontitis stage must contain only III and IV.",
    call. = FALSE
  )
}
if (!all(baseline$periodontitis_grade %in% c("B", "C"))) {
  stop(
    "Periodontitis grade must contain only B and C.",
    call. = FALSE
  )
}
if (!all(baseline$sex %in% c("female", "male"))) {
  stop(
    "Sex must contain only female and male.",
    call. = FALSE
  )
}

characteristic_specifications <- tribble(
  ~characteristic_order, ~characteristic, ~smd_basis, ~variable_type, ~variable,
  1L, "Age, years", "Continuous", "continuous", "age_years",
  2L, "Sex", "Male vs female", "binary", "male",
  3L, "Current nicotine use", "Current nicotine use: yes vs no", "binary", "current_nicotine",
  4L, "Periodontitis stage", "Stage IV vs Stage III", "binary", "stage_iv",
  5L, "Periodontitis grade", "Grade C vs Grade B", "binary", "grade_c",
  6L, "Bleeding on probing, %", "Continuous", "continuous", "bop_pct",
  7L, "Mean PPD, mm", "Continuous", "continuous", "mean_ppd_mm",
  8L, "Mean CAL, mm", "Continuous", "continuous", "mean_cal_mm",
  9L, "Plaque index, %", "Continuous", "continuous", "plaque_index_pct"
)

pairwise_contrasts <- tribble(
  ~contrast, ~group_1, ~group_0,
  "CSEO vs H2O", "CSEO", "H2O",
  "CHX vs H2O", "CHX", "H2O",
  "CHX vs CSEO", "CHX", "CSEO"
)

smd_long <- purrr::map_dfr(
  seq_len(nrow(characteristic_specifications)),
  function(specification_index) {
    specification <- characteristic_specifications[specification_index, ]
    purrr::map_dfr(
      seq_len(nrow(pairwise_contrasts)),
      function(contrast_index) {
        compute_smd_row(
          baseline,
          specification,
          pairwise_contrasts[contrast_index, ]
        )
      }
    )
  }
)

if (nrow(smd_long) != 27L) {
  stop(
    "Expected 27 long-format rows; found ",
    nrow(smd_long),
    ".",
    call. = FALSE
  )
}
if (any(!is.finite(smd_long$smd_signed)) ||
    any(!is.finite(smd_long$smd_absolute))) {
  affected <- smd_long %>%
    filter(!is.finite(smd_signed) | !is.finite(smd_absolute)) %>%
    transmute(diagnostic = paste(characteristic, contrast, sep = " / ")) %>%
    pull(diagnostic)
  stop(
    "Non-finite SMDs: ",
    paste(affected, collapse = "; "),
    ".",
    call. = FALSE
  )
}

compact_numeric <- purrr::map_dfr(
  seq_len(nrow(characteristic_specifications)),
  function(specification_index) {
    make_compact_row(
      baseline,
      characteristic_specifications[specification_index, ],
      smd_long
    )
  }
) %>%
  mutate(
    across(
      c(
        SMD_CSEO_vs_H2O,
        abs_SMD_CSEO_vs_H2O,
        SMD_CHX_vs_H2O,
        abs_SMD_CHX_vs_H2O,
        SMD_CHX_vs_CSEO,
        abs_SMD_CHX_vs_CSEO,
        max_absolute_SMD
      ),
      ~ round(.x, 3)
    )
  )

if (nrow(compact_numeric) != 9L) {
  stop(
    "Expected 9 compact rows; found ",
    nrow(compact_numeric),
    ".",
    call. = FALSE
  )
}

expected_summaries <- tribble(
  ~characteristic, ~H2O_summary, ~CSEO_summary, ~CHX_summary,
  "Age, years", "45.8 (6.1)", "46.9 (8.8)", "47.6 (9.0)",
  "Sex", "3/9 (33%)", "2/8 (25%)", "5/10 (50%)",
  "Current nicotine use", "4/9 (44%)", "1/8 (12%)", "3/10 (30%)",
  "Periodontitis stage", "2/9 (22%)", "2/8 (25%)", "2/10 (20%)",
  "Periodontitis grade", "8/9 (89%)", "6/8 (75%)", "8/10 (80%)",
  "Bleeding on probing, %", "61.7 (33.0)", "70.5 (26.8)", "64.9 (25.6)",
  "Mean PPD, mm", "3.7 (0.7)", "3.9 (0.7)", "3.6 (0.7)",
  "Mean CAL, mm", "4.3 (0.9)", "4.5 (1.2)", "4.3 (1.2)",
  "Plaque index, %", "69.6 (37.1)", "81.9 (27.3)", "73.0 (24.5)"
)

summary_validation <- compact_numeric %>%
  select(characteristic, H2O_summary, CSEO_summary, CHX_summary) %>%
  left_join(
    expected_summaries,
    by = "characteristic",
    suffix = c("_observed", "_expected")
  ) %>%
  mutate(
    matches = H2O_summary_observed == H2O_summary_expected &
      CSEO_summary_observed == CSEO_summary_expected &
      CHX_summary_observed == CHX_summary_expected
  )

if (any(!summary_validation$matches)) {
  diagnostic <- summary_validation %>%
    filter(!matches) %>%
    select(-matches)
  stop(
    paste0(
      "Table 1 summaries differ from the reference values:\n",
      paste(capture.output(print(diagnostic, n = Inf)), collapse = "\n")
    ),
    call. = FALSE
  )
}

expected_smd_wide <- tribble(
  ~characteristic, ~CSEO_vs_H2O, ~CHX_vs_H2O, ~CHX_vs_CSEO,
  "Age, years", 0.145, 0.236, 0.081,
  "Sex", -0.184, 0.343, 0.535,
  "Current nicotine use", -0.757, -0.302, 0.438,
  "Periodontitis stage", 0.065, -0.055, -0.120,
  "Periodontitis grade", -0.367, -0.247, 0.120,
  "Bleeding on probing, %", 0.294, 0.110, -0.214,
  "Mean PPD, mm", 0.189, -0.161, -0.338,
  "Mean CAL, mm", 0.172, 0.007, -0.143,
  "Plaque index, %", 0.378, 0.110, -0.342
)

expected_smd_long <- bind_rows(
  expected_smd_wide %>%
    transmute(
      characteristic,
      contrast = "CSEO vs H2O",
      expected_smd = CSEO_vs_H2O
    ),
  expected_smd_wide %>%
    transmute(
      characteristic,
      contrast = "CHX vs H2O",
      expected_smd = CHX_vs_H2O
    ),
  expected_smd_wide %>%
    transmute(
      characteristic,
      contrast = "CHX vs CSEO",
      expected_smd = CHX_vs_CSEO
    )
)

smd_validation <- smd_long %>%
  select(characteristic, contrast, observed_smd = smd_signed) %>%
  left_join(
    expected_smd_long,
    by = c("characteristic", "contrast")
  ) %>%
  mutate(
    absolute_difference = abs(observed_smd - expected_smd),
    within_tolerance = absolute_difference <= 0.005
  )

if (any(is.na(smd_validation$expected_smd)) ||
    any(!smd_validation$within_tolerance)) {
  diagnostic <- smd_validation %>%
    filter(is.na(expected_smd) | !within_tolerance) %>%
    mutate(across(where(is.numeric), ~ round(.x, 6)))
  stop(
    paste0(
      "Missing or mismatched reference SMDs (tolerance 0.005):\n",
      paste(capture.output(print(diagnostic, n = Inf)), collapse = "\n")
    ),
    call. = FALSE
  )
}

compact_tsv <- format_compact_smd_columns(compact_numeric)

formula_notes <- tribble(
  ~Item, ~Description,
  "Purpose", "Baseline covariate balance across the three treatment groups.",
  "Continuous SMD formula", "(mean1 - mean0) / sqrt((SD1^2 + SD0^2) / 2)",
  "Binary SMD formula", "(p1 - p0) / sqrt((p1(1-p1) + p0(1-p0)) / 2)",
  "Sign convention", "A positive SMD means the first group has the higher mean or prevalence.",
  "Absolute SMD", "Magnitude of the pairwise difference, regardless of direction.",
  "Interpretation", "SMDs describe baseline balance; they are not hypothesis tests. No cutoff proves equivalence."
)

subject_ids <- unique(baseline$subject_id)
assert_no_identifier_cells(smd_long, subject_ids, "Long-format table")
assert_no_identifier_cells(compact_tsv, subject_ids, "Compact table")
assert_no_identifier_cells(formula_notes, subject_ids, "Formula-notes table")

dir.create(
  file.path("results", "tables"),
  showWarnings = FALSE,
  recursive = TRUE
)
dir.create(
  file.path("results", "logs"),
  showWarnings = FALSE,
  recursive = TRUE
)

readr::write_tsv(smd_long, output_long_path, na = "")
readr::write_tsv(compact_tsv, output_compact_path, na = "")
workbook_package <- write_excel_workbook(
  output_workbook_path,
  compact_numeric,
  formula_notes
)

result_paths <- c(
  output_long_path,
  output_compact_path,
  output_workbook_path
)
missing_result_paths <- result_paths[!file.exists(result_paths)]
if (length(missing_result_paths) > 0L) {
  stop(
    "Missing result files: ",
    paste(missing_result_paths, collapse = ", "),
    ".",
    call. = FALSE
  )
}

if (identical(workbook_package, "openxlsx")) {
  workbook_sheets <- openxlsx::getSheetNames(output_workbook_path)
  if (!identical(workbook_sheets, c("Baseline_balance", "Formula_notes"))) {
    stop(
      "Expected workbook sheets Baseline_balance and Formula_notes in that order; found ",
      paste(workbook_sheets, collapse = ", "),
      ".",
      call. = FALSE
    )
  }

  workbook_balance <- openxlsx::read.xlsx(
    output_workbook_path,
    sheet = "Baseline_balance",
    check.names = FALSE
  )
  workbook_notes <- openxlsx::read.xlsx(
    output_workbook_path,
    sheet = "Formula_notes",
    check.names = FALSE
  )
  assert_no_identifier_cells(
    workbook_balance,
    subject_ids,
    "Baseline_balance worksheet"
  )
  assert_no_identifier_cells(
    workbook_notes,
    subject_ids,
    "Formula_notes worksheet"
  )
}

special_case_notes <- unique(smd_long$note[nzchar(smd_long$note)])
if (length(special_case_notes) == 0L) {
  special_case_notes <- "none"
}

run_completion <- Sys.time()
group_count_text <- paste(
  names(observed_group_counts),
  observed_group_counts,
  sep = " = ",
  collapse = ", "
)

log_lines <- c(
  "Standardized mean differences for baseline characteristics",
  paste0("Started: ", format(run_start, "%Y-%m-%d %H:%M:%S %Z")),
  paste0(
    "Finished: ",
    format(run_completion, "%Y-%m-%d %H:%M:%S %Z")
  ),
  paste0("Repository: ", normalizePath(repo_root, winslash = "/")),
  paste0("Input: ", normalizePath(input_path, winslash = "/")),
  paste0("Participants: ", unique_participant_count),
  paste0("Groups: ", group_count_text),
  "Required columns: 12/12 present.",
  "Input participant IDs: 27 unique; none blank or duplicated.",
  "SMD inputs: complete.",
  "Smoking status: complete; current nicotine use is the binary SMD variable.",
  "Ranges checked: age, BOP, PPD, CAL, and plaque index.",
  "Categories checked: group, sex, nicotine use, stage, and grade.",
  recoding_lines,
  "Table 1 summaries: 27/27 matched the reference values.",
  "Signed SMDs: 27/27 within 0.005 of the reference values.",
  "Output rows: 27 long-format and 9 compact.",
  "Finite SMDs: 27/27.",
  paste0("Workbook writer: ", workbook_package),
  "Workbook sheets: Baseline_balance, Formula_notes.",
  "Contrast direction: CSEO - H2O; CHX - H2O; CHX - CSEO.",
  paste0("SMD notes: ", paste(special_case_notes, collapse = " | ")),
  paste0("Long table: ", normalizePath(output_long_path, winslash = "/")),
  paste0("Compact table: ", normalizePath(output_compact_path, winslash = "/")),
  paste0("Workbook: ", normalizePath(output_workbook_path, winslash = "/")),
  paste0(
    "Log: ",
    file.path(normalizePath(repo_root, winslash = "/"), output_log_path)
  ),
  "Output privacy: no participant IDs in result tables, workbook, or log."
)

session_info_lines <- capture.output(sessionInfo())
assert_no_identifier_tokens(
  c(log_lines, session_info_lines),
  subject_ids,
  "Run log"
)
write_log(output_log_path, log_lines, session_info_lines)

if (!file.exists(output_log_path)) {
  stop("Run log was not created: ", output_log_path, ".", call. = FALSE)
}

message("Baseline SMD analysis complete.")
message("Wrote: ", output_long_path)
message("Wrote: ", output_compact_path)
message("Wrote: ", output_workbook_path)
message("Wrote: ", output_log_path)
