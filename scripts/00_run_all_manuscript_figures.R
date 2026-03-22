#!/usr/bin/env Rscript

rstudio_available <- requireNamespace("rstudioapi", quietly = TRUE) &&
  rstudioapi::isAvailable()

get_script_path <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) > 0) {
    return(normalizePath(sub("^--file=", "", file_arg[1])))
  } else if (rstudio_available) {
    return(normalizePath(getwd()))
  }
  stop("Unable to determine script path.", call. = FALSE)
}

repo_root <- normalizePath(file.path(dirname(get_script_path()), ".."))
if (rstudio_available) repo_root <- normalizePath(getwd())
setwd(repo_root)

results_dirs <- c("results", "results/figures", "results/tables", "results/logs")
for (dir_path in results_dirs) {
  if (!dir.exists(dir_path)) dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
}

log_path <- file.path("results", "logs", "run_all_manuscript_figures.txt")
log_lines <- c(
  paste0("Run started: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
  ""
)

run_step <- function(script_path) {
  timestamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")
  line <- paste0("[", timestamp, "] Running ", script_path)
  message(line)
  log_lines <<- c(log_lines, line)

  status <- system2("Rscript", script_path)
  if (!identical(status, 0L)) {
    stop("Script failed: ", script_path, call. = FALSE)
  }
}

scripts <- c(
  "scripts/01_alpha_diversity_longitudinal_nofilters.R",
  "scripts/02_beta_diversity_bray_longitudinal.R",
  "scripts/03_taxonomic_composition_and_differential_abundance_CLR.R",
  "scripts/04_species_heatmap_descriptive_Normalised.R",
  "scripts/05_guild_level_analysis_Boxplots.R"
)

for (script_path in scripts) {
  run_step(script_path)
}

log_lines <- c(
  log_lines,
  "",
  paste0("Run finished: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"))
)
writeLines(log_lines, log_path)
message("All manuscript scripts completed successfully.")
