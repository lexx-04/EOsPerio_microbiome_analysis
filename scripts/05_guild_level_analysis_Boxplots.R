#!/usr/bin/env Rscript

# Guild-level longitudinal analysis for EOsPerio saliva trial
# Primary analysis: baseline-adjusted week2 comparison vs H2O
# Secondary: within-group paired change and delta-model sensitivity
# Figure display uses raw relative-abundance percentages for readability, while
# inferential models use transformed abundances with a global pseudocount.

suppressPackageStartupMessages({
  required_pkgs <- c(
    "readr", "dplyr", "tidyr", "stringr", "ggplot2",
    "emmeans", "broom", "patchwork"
  )
  missing <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop(
      "Missing required packages: ", paste(missing, collapse = ", "), "\n",
      "Please install them before running this script.", call. = FALSE
    )
  }
  library(readr)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(emmeans)
  library(broom)
  library(patchwork)
})

# -----------------------------
# User-editable parameters
# -----------------------------
metadata_file <- "data/metadata.csv"
abundance_file <- "data/species_abundance.csv"
mapping_file <- "data/guild_species_annotations.csv"


# Optional sensitivity: exclusive category assignment
run_exclusive_sensitivity <- FALSE
# Update precedence order if needed
exclusive_precedence <- c(
  "Red complex",
  "Periodontal inflammation",
  "Malodorous",
  "Acidogenic",
  "Nitrate reducers",
  "Other commensals"
)

# Plot options
show_subject_lines <- FALSE
save_points_supplementary <- FALSE

results_root <- "results"
figure_dir <- file.path(results_root, "figures")
table_dir <- file.path(results_root, "tables")
log_dir <- file.path(results_root, "logs")
for (dir_path in c(results_root, figure_dir, table_dir, log_dir)) {
  if (!dir.exists(dir_path)) dir.create(dir_path, recursive = TRUE, showWarnings = FALSE)
}

# Output files
fig_pdf <- file.path(figure_dir, "guild_abundance_longitudinal.pdf")
fig_png <- file.path(figure_dir, "guild_abundance_longitudinal.png")
fig_supp_pdf <- file.path(figure_dir, "guild_abundance_longitudinal_points_only_supplementary.pdf")
fig_supp_png <- file.path(figure_dir, "guild_abundance_longitudinal_points_only_supplementary.png")

out_guild_sample <- file.path(table_dir, "guild_abundance_per_sample.csv")
out_guild_membership <- file.path(table_dir, "guild_species_membership_primary.csv")
out_summary <- file.path(table_dir, "guild_summary_by_group_time.csv")
out_primary <- file.path(table_dir, "guild_primary_ancova_results.csv")
out_within <- file.path(table_dir, "guild_within_group_change_results.csv")
out_delta <- file.path(table_dir, "guild_delta_sensitivity_results.csv")
out_qc <- file.path(log_dir, "guild_analysis_QC.txt")

# -----------------------------
# Helper functions
# -----------------------------
stop_if_missing_cols <- function(df, cols, df_name) {
  missing <- setdiff(cols, colnames(df))
  if (length(missing) > 0) {
    stop(
      df_name, " is missing required columns: ", paste(missing, collapse = ", "),
      call. = FALSE
    )
  }
}

clean_species <- function(x) {
  stringr::str_squish(as.character(x))
}

yes_to_logical <- function(x) {
  x <- stringr::str_trim(stringr::str_to_lower(as.character(x)))
  x == "yes"
}

# -----------------------------
# Read inputs
# -----------------------------
meta_raw <- readr::read_csv(metadata_file, show_col_types = FALSE, name_repair = "minimal")
abund_raw <- readr::read_csv(abundance_file, show_col_types = FALSE, name_repair = "minimal")
map_raw <- readr::read_csv(
  mapping_file,
  show_col_types = FALSE,
  name_repair = "minimal",
  col_types = readr::cols(.default = readr::col_character())
)

# -----------------------------
# Validate columns
# -----------------------------
abundance_taxon_col <- names(abund_raw)[1]
if (!abundance_taxon_col %in% c("Taxon", "#NAME")) {
  stop("Abundance table must use 'Taxon' or '#NAME' as the first column.", call. = FALSE)
}
abund_raw <- abund_raw %>% rename(Taxon = all_of(abundance_taxon_col))

meta_required <- c("#NAME", "SubjectID", "Group", "Time")
abund_required <- c("Taxon")
map_required <- c(
  "#NAME",
  "Red complex",
  "Periodontal inflammation",
  "Malodorous",
  "Acidogenic",
  "Nitrate reducers",
  "Commensal"
)

stop_if_missing_cols(meta_raw, meta_required, "Metadata")
stop_if_missing_cols(abund_raw, abund_required, "Abundance table")
stop_if_missing_cols(map_raw, map_required, "Group mapping table")

# -----------------------------
# Clean metadata
# -----------------------------
meta <- meta_raw %>%
  mutate(
    `#NAME` = as.character(`#NAME`),
    SubjectID = as.character(SubjectID),
    Group = toupper(str_trim(as.character(Group))),
    Time = tolower(str_trim(as.character(Time)))
  )

# Keep a copy before filtering to complete pairs
meta_all <- meta

# Enforce allowed timepoints and groups
allowed_times <- c("baseline", "week2")
allowed_groups <- c("H2O", "CSEO", "CHX")

if (any(!meta$Time %in% allowed_times)) {
  bad <- unique(meta$Time[!meta$Time %in% allowed_times])
  stop("Unexpected Time values in metadata: ", paste(bad, collapse = ", "), call. = FALSE)
}
if (any(!meta$Group %in% allowed_groups)) {
  bad <- unique(meta$Group[!meta$Group %in% allowed_groups])
  stop("Unexpected Group values in metadata: ", paste(bad, collapse = ", "), call. = FALSE)
}

# Unique sample IDs
if (any(duplicated(meta$`#NAME`))) {
  dup <- meta$`#NAME`[duplicated(meta$`#NAME`)]
  stop("Duplicate sample IDs in metadata (#NAME): ", paste(unique(dup), collapse = ", "), call. = FALSE)
}

# Verify group assignment is constant within subject
grp_check <- meta %>%
  group_by(SubjectID) %>%
  summarise(n_groups = n_distinct(Group), .groups = "drop")
if (any(grp_check$n_groups > 1)) {
  bad_subj <- grp_check$SubjectID[grp_check$n_groups > 1]
  stop("Group assignment is not constant within SubjectID for: ", paste(bad_subj, collapse = ", "), call. = FALSE)
}

# Verify exactly one baseline and one week2 per subject
counts_by_time <- meta %>%
  count(SubjectID, Time, name = "n")
if (any(counts_by_time$n > 1)) {
  bad <- counts_by_time %>% filter(n > 1)
  stop("Multiple samples for the same SubjectID and Time. Resolve duplicates. Examples: ",
       paste(head(paste(bad$SubjectID, bad$Time, sep = ":"), 10), collapse = ", "), call. = FALSE)
}

# Keep only complete baseline-week2 pairs
subjects_complete <- meta %>%
  count(SubjectID, name = "n_time") %>%
  filter(n_time == 2) %>%
  pull(SubjectID)

subjects_incomplete <- setdiff(unique(meta$SubjectID), subjects_complete)

meta <- meta %>% filter(SubjectID %in% subjects_complete)

# -----------------------------
# Clean abundance table
# -----------------------------
# Preserve original species display names
abund <- abund_raw %>%
  mutate(
    species_display = as.character(Taxon),
    species_clean = clean_species(Taxon)
  ) %>%
  select(species_display, species_clean, everything())

# Check for duplicate species after cleaning and sum if needed
abund_dup <- abund %>% count(species_clean) %>% filter(n > 1)
if (nrow(abund_dup) > 0) {
  warning("Duplicate species after cleaning; summing rows for: ", paste(abund_dup$species_clean, collapse = ", "))
}

# Sum duplicates (if any)
# Convert sample columns to numeric safely
sample_cols <- setdiff(colnames(abund), c("species_display", "species_clean", "Taxon"))

abund_num <- abund %>%
  select(species_display, species_clean, all_of(sample_cols)) %>%
  mutate(across(all_of(sample_cols), as.numeric)) %>%
  group_by(species_clean) %>%
  summarise(
    species_display = first(species_display),
    across(all_of(sample_cols), ~ sum(.x, na.rm = TRUE)),
    .groups = "drop"
  )

# -----------------------------
# Verify metadata sample IDs match abundance columns
# -----------------------------
meta_samples_all <- sort(unique(meta_all$`#NAME`))
meta_samples <- sort(unique(meta$`#NAME`))
abund_samples <- sort(sample_cols)

if (!setequal(meta_samples_all, abund_samples)) {
  only_meta <- setdiff(meta_samples_all, abund_samples)
  only_abund <- setdiff(abund_samples, meta_samples_all)
  stop(
    "Metadata sample IDs and abundance table columns do not match.\n",
    if (length(only_meta) > 0) paste0("In metadata only: ", paste(only_meta, collapse = ", "), "\n") else "",
    if (length(only_abund) > 0) paste0("In abundance only: ", paste(only_abund, collapse = ", ")) else "",
    call. = FALSE
  )
}

# Reorder abundance columns to match metadata sample order
abund_num <- abund_num %>%
  select(species_clean, species_display, all_of(meta_samples))

# -----------------------------
# Normalize abundances to relative abundance
# -----------------------------
abund_mat <- as.matrix(abund_num[, meta_samples])
storage.mode(abund_mat) <- "numeric"

sample_sums <- colSums(abund_mat, na.rm = TRUE)

prop_close <- function(target, tol = 0.05) {
  mean(abs(sample_sums - target) / target < tol, na.rm = TRUE)
}

norm_status <- "counts"
if (prop_close(1) >= 0.9) {
  norm_status <- "relative_1"
  rel_mat <- abund_mat
} else if (prop_close(100) >= 0.9) {
  norm_status <- "relative_100"
  rel_mat <- abund_mat / 100
} else {
  rel_mat <- sweep(abund_mat, 2, sample_sums, "/")
}

min_nonzero <- min(rel_mat[rel_mat > 0], na.rm = TRUE)
pseudocount <- min_nonzero / 2
if (!is.finite(pseudocount) || pseudocount <= 0) pseudocount <- 1e-6

# -----------------------------
# Clean and process mapping table
# -----------------------------
map <- map_raw %>%
  mutate(
    species_display = as.character(`#NAME`),
    species_clean = clean_species(`#NAME`)
  )

# Convert Yes/No to logical
map <- map %>%
  mutate(
    `Red complex` = yes_to_logical(`Red complex`),
    `Periodontal inflammation` = yes_to_logical(`Periodontal inflammation`),
    Malodorous = yes_to_logical(Malodorous),
    Acidogenic = yes_to_logical(Acidogenic),
    `Nitrate reducers` = yes_to_logical(`Nitrate reducers`),
    Commensal = yes_to_logical(Commensal)
  )

# Collapse duplicates if needed (any Yes across duplicates)
map_dup <- map %>% count(species_clean) %>% filter(n > 1)
if (nrow(map_dup) > 0) {
  warning("Duplicate species in mapping after cleaning; collapsing with any(Yes). Examples: ",
          paste(head(map_dup$species_clean, 10), collapse = ", "))
}

map_clean <- map %>%
  group_by(species_clean) %>%
  summarise(
    species_display = first(species_display),
    `Red complex` = any(`Red complex`, na.rm = TRUE),
    `Periodontal inflammation` = any(`Periodontal inflammation`, na.rm = TRUE),
    Malodorous = any(Malodorous, na.rm = TRUE),
    Acidogenic = any(Acidogenic, na.rm = TRUE),
    `Nitrate reducers` = any(`Nitrate reducers`, na.rm = TRUE),
    Commensal = any(Commensal, na.rm = TRUE),
    .groups = "drop"
  )

# Track mapping presence in abundance table
map_clean <- map_clean %>%
  mutate(present_in_abundance = species_clean %in% abund_num$species_clean)

missing_mapped <- map_clean %>% filter(!present_in_abundance)
if (nrow(missing_mapped) > 0) {
  warning(
    "Mapped species absent from abundance table (showing up to 10): ",
    paste(head(missing_mapped$species_display, 10), collapse = ", ")
  )
}

# -----------------------------
# Define guilds (primary analysis)
# -----------------------------
map_guild <- map_clean %>%
  mutate(
    `Other commensals` = Commensal &
      !`Periodontal inflammation` & !Malodorous & !Acidogenic & !`Nitrate reducers`
  )

# Long membership for species present in abundance
guild_levels <- c(
  "Red complex",
  "Periodontal inflammation",
  "Malodorous",
  "Acidogenic",
  "Nitrate reducers",
  "Other commensals"
)

membership_long <- map_guild %>%
  filter(present_in_abundance) %>%
  select(species_clean, all_of(guild_levels)) %>%
  pivot_longer(
    cols = all_of(guild_levels),
    names_to = "Guild",
    values_to = "member"
  ) %>%
  filter(member) %>%
  select(species_clean, Guild) %>%
  left_join(
    abund_num %>% select(species_clean, species_display),
    by = "species_clean"
  )

# Save membership list
write_csv(membership_long, out_guild_membership)

# QC: counts per guild
guild_counts <- membership_long %>% count(Guild, name = "n_species") %>%
  right_join(tibble(Guild = guild_levels), by = "Guild") %>%
  mutate(n_species = ifelse(is.na(n_species), 0, n_species))
other_comm_count <- guild_counts$n_species[guild_counts$Guild == "Other commensals"]
if (length(other_comm_count) == 0) other_comm_count <- 0

# Overlaps
non_comm_cols <- c("Red complex", "Periodontal inflammation", "Malodorous", "Acidogenic", "Nitrate reducers")
map_overlap <- map_guild %>%
  mutate(non_comm_count = rowSums(across(all_of(non_comm_cols), as.integer)))

multi_non_comm <- map_overlap %>% filter(non_comm_count > 1 & present_in_abundance)

multi_any <- membership_long %>%
  count(species_clean, name = "n_guilds") %>%
  filter(n_guilds > 1)

# -----------------------------
# Compute guild abundance per sample
# -----------------------------
rel_long <- tibble(
  species_clean = abund_num$species_clean,
  species_display = abund_num$species_display
) %>%
  bind_cols(as.data.frame(rel_mat, check.names = FALSE)) %>%
  pivot_longer(
    cols = all_of(meta_samples),
    names_to = "SampleID",
    values_to = "rel_abundance"
  )

# Join to guild membership; species can contribute to multiple guilds
# (Primary analysis uses non-exclusive membership)
membership_join <- membership_long %>% select(species_clean, Guild)
if (packageVersion("dplyr") >= "1.1.0") {
  guild_long <- rel_long %>%
    inner_join(membership_join, by = "species_clean", relationship = "many-to-many") %>%
    group_by(SampleID, Guild) %>%
    summarise(guild_abundance = sum(rel_abundance, na.rm = TRUE), .groups = "drop")
} else {
  guild_long <- rel_long %>%
    inner_join(membership_join, by = "species_clean") %>%
    group_by(SampleID, Guild) %>%
    summarise(guild_abundance = sum(rel_abundance, na.rm = TRUE), .groups = "drop")
}

# Ensure all sample x guild combinations exist (fill missing with zero)
all_sample_guild <- expand.grid(
  SampleID = meta_samples,
  Guild = guild_levels,
  stringsAsFactors = FALSE
) %>% as_tibble()

guild_long <- all_sample_guild %>%
  left_join(guild_long, by = c("SampleID", "Guild")) %>%
  mutate(guild_abundance = ifelse(is.na(guild_abundance), 0, guild_abundance))

# Wide sample-level matrix
# Also compute percent for plotting
sample_guild_wide <- guild_long %>%
  mutate(guild_percent = 100 * guild_abundance) %>%
  pivot_wider(
    names_from = Guild,
    values_from = c(guild_abundance, guild_percent),
    names_sep = "__",
    values_fill = list(guild_abundance = 0, guild_percent = 0)
  )

# Attach metadata
sample_guild_wide <- meta %>%
  rename(SampleID = `#NAME`) %>%
  left_join(sample_guild_wide, by = "SampleID")

write_csv(sample_guild_wide, out_guild_sample)

# -----------------------------
# Long format for modeling and plotting
# -----------------------------
plot_long <- guild_long %>%
  left_join(meta %>% rename(SampleID = `#NAME`), by = "SampleID") %>%
  mutate(
    Guild = factor(Guild, levels = guild_levels),
    Group = factor(Group, levels = c("H2O", "CSEO", "CHX")),
    Time = factor(Time, levels = c("baseline", "week2")),
    guild_percent = 100 * guild_abundance
  )

# Summary stats for plotting
summary_by_group_time <- plot_long %>%
  group_by(Guild, Group, Time) %>%
  summarise(
    n = n(),
    mean_pct = mean(guild_percent, na.rm = TRUE),
    sd_pct = sd(guild_percent, na.rm = TRUE),
    se_pct = sd_pct / sqrt(n),
    ci_mult = ifelse(n > 1, qt(0.975, df = n - 1), NA_real_),
    ci_lower = ifelse(n > 1, mean_pct - ci_mult * se_pct, mean_pct),
    ci_upper = ifelse(n > 1, mean_pct + ci_mult * se_pct, mean_pct),
    .groups = "drop"
  ) %>%
  mutate(
    ci_lower = pmax(ci_lower, 0)
  )

write_csv(summary_by_group_time, out_summary)

# -----------------------------
# Primary ANCOVA: week2 ~ Group + baseline
# -----------------------------
wide_for_model <- plot_long %>%
  select(SubjectID, Group, Time, Guild, guild_abundance) %>%
  pivot_wider(names_from = Time, values_from = guild_abundance)

# Ensure complete pairs per guild
wide_for_model <- wide_for_model %>%
  filter(!is.na(baseline) & !is.na(week2))

fit_ancova_for_guild <- function(df_guild) {
  df_guild <- df_guild %>%
    mutate(
      baseline_log = log10(baseline + pseudocount),
      week2_log = log10(week2 + pseudocount)
    )
  fit <- lm(week2_log ~ Group + baseline_log, data = df_guild)
  emm <- emmeans(fit, ~ Group)

  # Primary contrasts vs H2O
  ctr_primary <- contrast(emm, method = "trt.vs.ctrl", ref = "H2O")
  primary <- as.data.frame(summary(ctr_primary, infer = c(TRUE, TRUE)))

  # Exploratory CHX vs CSEO
  ctr_expl <- contrast(emm, list("CHX vs CSEO" = c(0, -1, 1)))
  exploratory <- as.data.frame(summary(ctr_expl, infer = c(TRUE, TRUE)))

  list(primary = primary, exploratory = exploratory)
}

ancova_primary_list <- list()
ancova_expl_list <- list()

for (g in guild_levels) {
  df_g <- wide_for_model %>% filter(Guild == g)
  res <- fit_ancova_for_guild(df_g)

  p <- res$primary %>%
    mutate(Guild = g, contrast = as.character(contrast))
  e <- res$exploratory %>%
    mutate(Guild = g, contrast = as.character(contrast))

  ancova_primary_list[[g]] <- p
  ancova_expl_list[[g]] <- e
}

ancova_primary <- bind_rows(ancova_primary_list) %>%
  mutate(
    comparison_family = "Primary (vs H2O)",
    contrast_label = gsub(" - ", " vs ", contrast),
    estimate_ratio = 10^estimate,
    ratio_lower = 10^lower.CL,
    ratio_upper = 10^upper.CL
  )

# BH adjustment across 5 guilds x 2 primary contrasts
ancova_primary <- ancova_primary %>%
  mutate(q_value = p.adjust(p.value, method = "BH"))

# Exploratory CHX vs CSEO (secondary family of 5 tests)
ancova_expl <- bind_rows(ancova_expl_list) %>%
  mutate(
    comparison_family = "Exploratory (CHX vs CSEO)",
    contrast_label = gsub(" - ", " vs ", contrast),
    estimate_ratio = 10^estimate,
    ratio_lower = 10^lower.CL,
    ratio_upper = 10^upper.CL,
    q_value = p.adjust(p.value, method = "BH")
  )

# Save primary ANCOVA results (include exploratory flagged separately)
ancova_out <- bind_rows(ancova_primary, ancova_expl) %>%
  mutate(
    contrast = contrast_label,
    comparison_text = case_when(
      comparison_family == "Primary (vs H2O)" & contrast == "CSEO vs H2O" ~
        "Primary comparison: adjusted week2 guild abundance in CSEO vs H2O, controlling for baseline",
      comparison_family == "Primary (vs H2O)" & contrast == "CHX vs H2O" ~
        "Primary comparison: adjusted week2 guild abundance in CHX vs H2O, controlling for baseline",
      comparison_family == "Exploratory (CHX vs CSEO)" ~
        "Exploratory contrast: adjusted week2 guild abundance in CHX vs CSEO, controlling for baseline",
      TRUE ~ NA_character_
    )
  ) %>%
  select(
    Guild, contrast, comparison_family, comparison_text,
    estimate, lower.CL, upper.CL,
    estimate_ratio, ratio_lower, ratio_upper, p.value, q_value
  )

write_csv(ancova_out, out_primary)

# -----------------------------
# Secondary: within-group paired change
# -----------------------------
within_group_results <- wide_for_model %>%
  mutate(
    baseline_log = log10(baseline + pseudocount),
    week2_log = log10(week2 + pseudocount),
    delta_log = week2_log - baseline_log
  ) %>%
  group_by(Guild, Group) %>%
  summarise(
    n_pairs = n(),
    baseline_mean_pct = mean(100 * baseline, na.rm = TRUE),
    week2_mean_pct = mean(100 * week2, na.rm = TRUE),
    mean_delta_log10 = mean(delta_log, na.rm = TRUE),
    fold_change = 10^mean_delta_log10,
    p_value = {
      wt <- tryCatch(
        wilcox.test(delta_log, mu = 0, exact = FALSE),
        error = function(e) NULL
      )
      if (is.null(wt)) NA_real_ else wt$p.value
    },
    .groups = "drop"
  ) %>%
  mutate(
    comparison_text = "Within-group baseline-to-week2 change",
    q_value = p.adjust(p_value, method = "BH")
  )

write_csv(within_group_results, out_within)

# -----------------------------
# Secondary: delta-model sensitivity (delta_log ~ Group)
# -----------------------------
fit_delta_for_guild <- function(df_guild) {
  fit <- lm(delta_log ~ Group, data = df_guild)
  emm <- emmeans(fit, ~ Group)

  ctr_primary <- contrast(emm, method = "trt.vs.ctrl", ref = "H2O")
  primary <- as.data.frame(summary(ctr_primary, infer = c(TRUE, TRUE)))

  ctr_expl <- contrast(emm, list("CHX vs CSEO" = c(0, -1, 1)))
  exploratory <- as.data.frame(summary(ctr_expl, infer = c(TRUE, TRUE)))

  list(primary = primary, exploratory = exploratory)
}

wide_for_delta <- wide_for_model %>%
  mutate(
    baseline_log = log10(baseline + pseudocount),
    week2_log = log10(week2 + pseudocount),
    delta_log = week2_log - baseline_log
  )

sensitivity_primary_list <- list()
sensitivity_expl_list <- list()

for (g in guild_levels) {
  df_g <- wide_for_delta %>% filter(Guild == g)
  res <- fit_delta_for_guild(df_g)

  p <- res$primary %>%
    mutate(Guild = g, contrast = as.character(contrast))
  e <- res$exploratory %>%
    mutate(Guild = g, contrast = as.character(contrast))

  sensitivity_primary_list[[g]] <- p
  sensitivity_expl_list[[g]] <- e
}

sensitivity_primary <- bind_rows(sensitivity_primary_list) %>%
  mutate(
    comparison_family = "Delta model primary (vs H2O)",
    contrast_label = gsub(" - ", " vs ", contrast),
    estimate_ratio = 10^estimate,
    ratio_lower = 10^lower.CL,
    ratio_upper = 10^upper.CL
  ) %>%
  mutate(q_value = p.adjust(p.value, method = "BH"))

sensitivity_expl <- bind_rows(sensitivity_expl_list) %>%
  mutate(
    comparison_family = "Delta model exploratory (CHX vs CSEO)",
    contrast_label = gsub(" - ", " vs ", contrast),
    estimate_ratio = 10^estimate,
    ratio_lower = 10^lower.CL,
    ratio_upper = 10^upper.CL,
    q_value = p.adjust(p.value, method = "BH")
  )

sensitivity_out <- bind_rows(sensitivity_primary, sensitivity_expl) %>%
  select(
    Guild, contrast = contrast_label, comparison_family, estimate, lower.CL, upper.CL,
    estimate_ratio, ratio_lower, ratio_upper, p.value, q_value
  )

write_csv(sensitivity_out, out_delta)

# -----------------------------
# Optional exclusive category-assignment sensitivity (not primary)
# -----------------------------
if (isTRUE(run_exclusive_sensitivity)) {
  # This creates a single exclusive guild assignment per species
  # according to `exclusive_precedence`.
  map_excl <- map_guild %>%
    rowwise() %>%
    mutate(
      exclusive_guild = {
        g <- exclusive_precedence[which(c_across(all_of(exclusive_precedence)))[1]]
        if (length(g) == 0) NA_character_ else g
      }
    ) %>%
    ungroup()

  message("Exclusive sensitivity assignment created (not used for primary analysis).")
}

# -----------------------------
# Build multi-panel figure
# -----------------------------
# Colors
arm_colors <- c(H2O = "#4D4D4D", CSEO = "#9E9E9E", CHX = "#D9D9D9")

# Manual x positions to keep grouped bars per timepoint
n_groups <- length(levels(plot_long$Group))
dodge_width <- 0.8
bar_width <- dodge_width / n_groups * 0.7

plot_long <- plot_long %>%
  mutate(
    Time_num = as.numeric(Time),
    group_index = as.numeric(Group),
    x_pos = Time_num + (group_index - (n_groups + 1) / 2) * (dodge_width / n_groups)
  )

summary_by_group_time <- summary_by_group_time %>%
  mutate(
    Time_num = as.numeric(Time),
    group_index = as.numeric(Group),
    x_pos = Time_num + (group_index - (n_groups + 1) / 2) * (dodge_width / n_groups)
  )

format_pct <- function(x) {
  ifelse(is.na(x), "NA", sprintf("%+d%%", round(x)))
}

format_q <- function(q) {
  ifelse(is.na(q), "NA", ifelse(q < 0.001, "<0.001", sprintf("%.3f", q)))
}

format_q_star <- function(q) {
  base <- format_q(q)
  ifelse(!is.na(q) & q < 0.05, paste0(base, "*"), base)
}

annot_block <- ancova_primary %>%
  filter(contrast_label %in% c("CSEO vs H2O", "CHX vs H2O")) %>%
  mutate(
    pct_diff = 100 * (estimate_ratio - 1),
    pct_label = format_pct(pct_diff),
    q_label = format_q_star(q_value),
    line = paste0(contrast_label, ": ", pct_label, ", q=", q_label)
  ) %>%
  arrange(Guild, match(contrast_label, c("CSEO vs H2O", "CHX vs H2O"))) %>%
  group_by(Guild) %>%
  summarise(label = paste(line, collapse = "\n"), .groups = "drop")

panel_y <- plot_long %>%
  group_by(Guild) %>%
  summarise(y_max = max(guild_percent, na.rm = TRUE), .groups = "drop") %>%
  mutate(
    y_max = ifelse(!is.finite(y_max) | y_max <= 0, 1, y_max),
    y_plot = y_max * 1.25,
    y_annot = y_max * 1.20
  )

plot_guild <- function(guild_name, show_points = FALSE) {
  s <- summary_by_group_time %>% filter(Guild == guild_name)
  a <- annot_block %>% filter(Guild == guild_name)
  y_info <- panel_y %>% filter(Guild == guild_name)
  y_upper <- y_info$y_plot[1]
  y_annot <- y_info$y_annot[1]
  if (!is.finite(y_upper) || y_upper <= 0) y_upper <- 1
  if (!is.finite(y_annot) || y_annot <= 0) y_annot <- 0.9 * y_upper

  p <- ggplot() +
    geom_boxplot(
      data = plot_long %>% filter(Guild == guild_name),
      aes(x = x_pos, y = guild_percent, fill = Group, group = interaction(Time, Group)),
      width = bar_width,
      outlier.shape = NA,
      color = "black",
      linewidth = 0.35
    ) +
    geom_jitter(
      data = plot_long %>% filter(Guild == guild_name),
      aes(x = x_pos, y = guild_percent, fill = Group),
      width = bar_width * 0.25,
      height = 0,
      shape = 21,
      color = "black",
      alpha = 0.6,
      size = 1.2,
      stroke = 0.2
    ) +
    geom_label(
      data = a,
      aes(x = 2.45, y = y_annot, label = label),
      hjust = 1,
      vjust = 1,
      size = 3,
      lineheight = 1.05,
      linewidth = 0,
      label.padding = grid::unit(0.12, "lines"),
      fill = "white",
      alpha = 0.85
    ) +
    scale_x_continuous(
      breaks = c(1, 2),
      labels = c("baseline", "week2"),
      limits = c(0.5, 2.5)
    ) +
    scale_fill_manual(values = arm_colors, name = "Group") +
    labs(
      title = guild_name,
      x = NULL,
      y = "Guild relative abundance (%)"
    ) +
    coord_cartesian(ylim = c(0, y_upper)) +
    theme_classic(base_size = 12) +
    theme(
      plot.title = element_text(color = "black", face = "bold"),
      axis.line = element_line(color = "black"),
      axis.ticks = element_line(color = "black"),
      panel.grid.major.y = element_line(color = "grey90", linewidth = 0.25),
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      legend.position = "bottom"
    )

  p
}

plots <- lapply(guild_levels, plot_guild)

subject_counts <- meta %>%
  distinct(SubjectID, Group) %>%
  count(Group, name = "n") %>%
  mutate(Group = factor(Group, levels = c("H2O", "CSEO", "CHX"))) %>%
  arrange(Group)

n_caption <- paste0(
  "Paired subjects: ",
  paste(subject_counts$Group, subject_counts$n, collapse = ", ")
)

caption_text <- paste0(
  "Boxplots show median and interquartile range; points represent individual subjects. ",
  "Panel annotations show baseline-adjusted week2 comparisons vs H2O (BH-adjusted q-values). ",
  n_caption
)

combined_plot <- (plots[[1]] | plots[[2]]) /
  (plots[[3]] | plots[[4]]) /
  (plots[[5]] | plots[[6]]) +
  plot_layout(guides = "collect")

combined_plot <- combined_plot + plot_annotation(caption = caption_text)
combined_plot <- combined_plot &
  theme(
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    plot.caption = element_text(size = 10, hjust = 0)
  )

# Save figure
# Use a white background for figure output

ggsave(fig_pdf, combined_plot, width = 10, height = 12, units = "in", bg = "white")
ggsave(fig_png, combined_plot, width = 10, height = 12, units = "in", dpi = 300, bg = "white")

if (isTRUE(save_points_supplementary)) {
  plots_points <- lapply(guild_levels, function(g) plot_guild(g, show_points = TRUE))
  combined_points <- (plots_points[[1]] | plots_points[[2]]) /
    (plots_points[[3]] | plots_points[[4]]) /
    (plots_points[[5]] | plots_points[[6]]) +
    plot_layout(guides = "collect")
  combined_points <- combined_points + plot_annotation(caption = caption_text)
  combined_points <- combined_points &
    theme(
      legend.position = "bottom",
      legend.title = element_text(face = "bold"),
      plot.caption = element_text(size = 10, hjust = 0)
    )
  ggsave(fig_supp_pdf, combined_points, width = 10, height = 12, units = "in", bg = "white")
  ggsave(fig_supp_png, combined_points, width = 10, height = 12, units = "in", dpi = 300, bg = "white")
}

# -----------------------------
# QC summary
# -----------------------------
qc_lines <- c(
  "Guild analysis QC summary",
  paste0("Timestamp: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
  "",
  paste0("Metadata samples (input): ", nrow(meta_raw)),
  paste0("Samples retained (baseline/week2, paired): ", nrow(meta)),
  paste0("Subjects retained (paired): ", length(unique(meta$SubjectID))),
  paste0("Subjects dropped (incomplete pairs): ", length(subjects_incomplete)),
  if (length(subjects_incomplete) > 0) paste0("  Examples: ", paste(head(subjects_incomplete, 10), collapse = ", ")) else "  Examples: none",
  paste0("Subjects per arm: ", paste(subject_counts$Group, subject_counts$n, collapse = ", ")),
  paste0("Normalization status: ", norm_status),
  "",
  "Mapped species missing from abundance table:",
  paste0("  Count: ", nrow(missing_mapped)),
  if (nrow(missing_mapped) > 0) paste0("  Examples: ", paste(head(missing_mapped$species_display, 10), collapse = ", ")) else "  Examples: none",
  "",
  "Guild species counts (primary analysis):",
  paste0("  ", paste(guild_counts$Guild, guild_counts$n_species, sep = ": ", collapse = "; ")),
  paste0("Other commensals count: ", other_comm_count),
  "",
  paste0("Species overlapping multiple non-commensal guilds (count): ", nrow(multi_non_comm)),
  if (nrow(multi_non_comm) > 0) paste0("  Examples: ", paste(head(multi_non_comm$species_display, 10), collapse = ", ")) else "  Examples: none",
  paste0("Species in multiple guilds (any overlap) count: ", nrow(multi_any))
)

writeLines(qc_lines, out_qc)

message("Analysis complete. Outputs written:")
message("  ", fig_pdf)
message("  ", fig_png)
if (isTRUE(save_points_supplementary)) {
  message("  ", fig_supp_pdf)
  message("  ", fig_supp_png)
}
message("  ", out_guild_sample)
message("  ", out_guild_membership)
message("  ", out_summary)
message("  ", out_primary)
message("  ", out_within)
message("  ", out_delta)
message("  ", out_qc)
