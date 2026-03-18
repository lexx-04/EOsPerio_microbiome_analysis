#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(readr)
  library(ggplot2)
  library(patchwork)
  library(vegan)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(broom)
  library(broom.mixed)
})

options(stringsAsFactors = FALSE)

# =============================
# Logging helpers
# =============================
log_lines <- character()
log_msg <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n")
  log_lines <<- c(log_lines, msg)
}

# =============================
# Core helper functions
# =============================
clean_sample_id <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)
  x <- str_replace(x, "^X(?=\\d)", "")
  x
}

fmt_q <- function(q) {
  vapply(q, function(x) {
    if (is.na(x)) return("q = NA")
    if (x < 0.001) return("q < 0.001*")
    lab <- sprintf("q = %.3f", x)
    if (x < 0.05) lab <- paste0(lab, "*")
    lab
  }, character(1))
}

fmt_p <- function(p) {
  vapply(p, function(x) {
    if (is.na(x)) return("p = NA")
    if (x < 0.001) return("p < 0.001*")
    lab <- sprintf("p = %.3f", x)
    if (x < 0.05) lab <- paste0(lab, "*")
    lab
  }, character(1))
}

resolve_input_path <- function(preferred, fallbacks = character()) {
  candidates <- c(preferred, fallbacks)
  for (p in candidates) {
    if (file.exists(p)) return(p)
  }
  stop("Input file not found. Tried: ", paste(candidates, collapse = ", "))
}

prepare_metadata <- function(path) {
  meta <- data.table::fread(path, data.table = FALSE)
  if (ncol(meta) < 4) {
    stop("Metadata must have at least 4 columns (sample_id, SubjectID, Group, Time).")
  }
  names(meta)[1] <- "sample_id"

  required <- c("sample_id", "SubjectID", "Group", "Time")
  missing <- setdiff(required, names(meta))
  if (length(missing) > 0) {
    stop("Metadata missing required columns: ", paste(missing, collapse = ", "))
  }

  meta <- meta %>%
    mutate(
      sample_id = clean_sample_id(sample_id),
      SubjectID = str_trim(as.character(SubjectID)),
      Group = str_trim(as.character(Group)),
      Time = str_trim(as.character(Time))
    )

  meta$Time <- meta$Time %>%
    str_replace_all("\\s+", "") %>%
    str_to_lower()

  allowed_time <- c("baseline", "week2")
  if (any(!meta$Time %in% allowed_time)) {
    bad <- unique(meta$Time[!meta$Time %in% allowed_time])
    stop("Unexpected Time values after standardization: ", paste(bad, collapse = ", "))
  }

  raw_group <- meta$Group
  meta$Group <- factor(raw_group, levels = c("H2O", "CSEO", "CHX"))
  meta$Time <- factor(meta$Time, levels = c("baseline", "week2"))

  if (any(is.na(meta$Group))) {
    bad <- unique(as.character(raw_group[is.na(meta$Group)]))
    stop("Unexpected Group values after trimming: ", paste(bad, collapse = ", "))
  }

  meta <- meta %>%
    rename(
      subject_id = SubjectID,
      group = Group,
      time = Time
    )

  meta
}

prepare_abundance_table <- function(path) {
  abn <- data.table::fread(path, data.table = FALSE)
  if (ncol(abn) < 2) {
    stop("Abundance table must have at least 2 columns (feature + samples).")
  }
  names(abn)[1] <- "feature"
  sample_ids <- clean_sample_id(names(abn)[-1])
  names(abn)[-1] <- sample_ids
  abn
}

apply_alias_map <- function(ids, alias_map) {
  if (length(alias_map) == 0) {
    return(list(ids = ids, remapped = character()))
  }
  ids_new <- ids
  remapped <- character()
  for (old_id in names(alias_map)) {
    new_id <- alias_map[[old_id]]
    hit <- ids_new == old_id
    if (any(hit)) {
      ids_new[hit] <- new_id
      remapped <- c(remapped, paste0(old_id, " -> ", new_id))
    }
  }
  list(ids = ids_new, remapped = unique(remapped))
}

align_metadata_and_abundance <- function(meta, abn, alias_map) {
  # Apply alias map to metadata
  meta_map <- apply_alias_map(meta$sample_id, alias_map)
  meta$sample_id <- meta_map$ids

  # Apply alias map to abundance sample IDs
  abn_ids <- names(abn)[-1]
  abn_map <- apply_alias_map(abn_ids, alias_map)
  names(abn)[-1] <- abn_map$ids

  remapped <- unique(c(meta_map$remapped, abn_map$remapped))

  # Check for duplicates after mapping
  if (any(duplicated(meta$sample_id))) {
    dup <- unique(meta$sample_id[duplicated(meta$sample_id)])
    stop("Duplicate sample_id values in metadata after cleaning/aliasing: ", paste(dup, collapse = ", "))
  }
  if (any(duplicated(names(abn)[-1]))) {
    dup <- unique(names(abn)[-1][duplicated(names(abn)[-1])])
    stop("Duplicate sample IDs in abundance table after cleaning/aliasing: ", paste(dup, collapse = ", "))
  }

  meta_ids <- meta$sample_id
  abn_ids <- names(abn)[-1]

  unmatched_meta <- setdiff(meta_ids, abn_ids)
  unmatched_abn <- setdiff(abn_ids, meta_ids)

  matched_ids <- intersect(meta_ids, abn_ids)
  meta_matched <- meta %>% filter(sample_id %in% matched_ids)
  meta_matched <- meta_matched %>% arrange(match(sample_id, meta_ids))

  abn_matched <- abn[, c("feature", matched_ids), drop = FALSE]

  list(
    meta = meta_matched,
    abn = abn_matched,
    unmatched_meta = unmatched_meta,
    unmatched_abn = unmatched_abn,
    remapped = remapped
  )
}

filter_features_for_alpha <- function(counts_mat, min_count = 10, min_prev = 0.10, lowvar_remove_prop = 0.10) {
  n_features_before <- nrow(counts_mat)
  n_samples <- ncol(counts_mat)

  prev <- rowSums(counts_mat >= min_count) / n_samples
  keep_prev <- prev >= min_prev
  counts_prev <- counts_mat[keep_prev, , drop = FALSE]
  n_after_prev <- nrow(counts_prev)

  if (n_after_prev < 2) {
    stop("Too few features after prevalence filtering (<2).")
  }

  tss <- colSums(counts_prev)
  rel <- sweep(counts_prev, 2, tss, FUN = "/")
  rel[, tss == 0] <- 0

  iqr_vals <- apply(rel, 1, IQR, na.rm = TRUE)
  n_remove <- floor(lowvar_remove_prop * nrow(counts_prev))
  keep_iqr <- rep(TRUE, nrow(counts_prev))
  if (n_remove > 0) {
    remove_idx <- order(iqr_vals, decreasing = FALSE, na.last = TRUE)[seq_len(n_remove)]
    keep_iqr[remove_idx] <- FALSE
  }
  counts_final <- counts_prev[keep_iqr, , drop = FALSE]
  n_after_iqr <- nrow(counts_final)

  if (n_after_iqr < 2) {
    stop("Too few features after IQR filtering (<2).")
  }

  list(
    counts = counts_final,
    n_before = n_features_before,
    n_after_prev = n_after_prev,
    n_after_iqr = n_after_iqr
  )
}

compute_alpha_metrics <- function(counts_filtered, counts_unfiltered, meta) {
  counts_sf <- t(counts_filtered)
  shannon <- vegan::diversity(counts_sf, index = "shannon")
  simpson <- vegan::diversity(counts_sf, index = "simpson")
  observed <- vegan::specnumber(counts_sf)

  reads_total <- colSums(counts_unfiltered)
  reads_filtered <- colSums(counts_filtered)

  alpha_df <- data.frame(
    sample_id = names(shannon),
    reads_total = as.numeric(reads_total[names(shannon)]),
    reads_filtered = as.numeric(reads_filtered[names(shannon)]),
    Shannon = as.numeric(shannon),
    Simpson = as.numeric(simpson),
    Observed = as.numeric(observed),
    stringsAsFactors = FALSE
  )

  alpha_df <- alpha_df %>%
    left_join(meta %>% select(sample_id, subject_id, group, time), by = "sample_id") %>%
    select(sample_id, subject_id, group, time, reads_total, reads_filtered, Shannon, Simpson, Observed)

  alpha_df
}

run_mixed_models <- function(alpha_df, level_label) {
  # Only complete paired subjects
  subj_summary <- alpha_df %>%
    group_by(subject_id) %>%
    summarise(
      n_baseline = sum(time == "baseline"),
      n_week2 = sum(time == "week2"),
      n_groups = n_distinct(group),
      groups = paste(unique(as.character(group)), collapse = ";"),
      .groups = "drop"
    )

  incomplete <- subj_summary %>%
    filter(!(n_baseline == 1 & n_week2 == 1 & n_groups == 1))

  complete_subjects <- subj_summary %>%
    filter(n_baseline == 1 & n_week2 == 1 & n_groups == 1) %>%
    pull(subject_id)

  paired_df <- alpha_df %>%
    filter(subject_id %in% complete_subjects) %>%
    mutate(
      group = factor(group, levels = c("H2O", "CSEO", "CHX")),
      time = factor(time, levels = c("baseline", "week2"))
    )

  if (nrow(paired_df) == 0) {
    stop("No complete paired subjects available for mixed models at level: ", level_label)
  }

  # Log-transform reads_total
  paired_df <- paired_df %>%
    mutate(log_reads_total = log(reads_total))

  if (any(!is.finite(paired_df$log_reads_total))) {
    log_msg("Warning: Non-finite log_reads_total detected at level ", level_label, ".")
  }

  # Shannon model
  fit_shannon <- lmerTest::lmer(
    Shannon ~ group * time + log_reads_total + (1 | subject_id),
    data = paired_df,
    REML = FALSE
  )

  # Simpson model on logit
  simpson_clamped <- pmin(pmax(paired_df$Simpson, 1e-6), 1 - 1e-6)
  paired_df$Simpson_logit <- qlogis(simpson_clamped)

  fit_simpson <- lmerTest::lmer(
    Simpson_logit ~ group * time + log_reads_total + (1 | subject_id),
    data = paired_df,
    REML = FALSE
  )

  # Fixed effects ANOVA tables
  anova_shannon <- anova(fit_shannon)
  anova_simpson <- anova(fit_simpson)

  fixed_shannon <- data.frame(term = rownames(anova_shannon), anova_shannon, row.names = NULL)
  fixed_simpson <- data.frame(term = rownames(anova_simpson), anova_simpson, row.names = NULL)

  fixed_shannon$metric <- "Shannon"
  fixed_simpson$metric <- "Simpson"
  fixed_shannon$level <- level_label
  fixed_simpson$level <- level_label

  fixed_effects <- bind_rows(fixed_shannon, fixed_simpson)

  # Within-group contrasts (baseline -> week2)
  emm_shannon <- emmeans(fit_shannon, ~ time | group)
  within_shannon <- contrast(emm_shannon, list("baseline_to_week2" = c(-1, 1))) %>%
    summary(infer = TRUE) %>%
    as.data.frame()
  within_shannon$metric <- "Shannon"

  emm_simpson <- emmeans(fit_simpson, ~ time | group)
  within_simpson <- contrast(emm_simpson, list("baseline_to_week2" = c(-1, 1))) %>%
    summary(infer = TRUE) %>%
    as.data.frame()
  within_simpson$metric <- "Simpson"

  within_all <- bind_rows(within_shannon, within_simpson) %>%
    rename(p_value = p.value) %>%
    group_by(metric) %>%
    mutate(q_value = p.adjust(p_value, method = "BH")) %>%
    ungroup() %>%
    mutate(level = level_label)

  # DiD contrasts vs H2O
  emm_did_shannon <- emmeans(fit_shannon, ~ group * time)
  did_shannon <- contrast(emm_did_shannon, list(
    "CSEO_vs_H2O" = c(1, -1, -1, 1, 0, 0),
    "CHX_vs_H2O" = c(1, -1, 0, 0, -1, 1)
  )) %>%
    summary(infer = TRUE) %>%
    as.data.frame()
  did_shannon$metric <- "Shannon"

  emm_did_simpson <- emmeans(fit_simpson, ~ group * time)
  did_simpson <- contrast(emm_did_simpson, list(
    "CSEO_vs_H2O" = c(1, -1, -1, 1, 0, 0),
    "CHX_vs_H2O" = c(1, -1, 0, 0, -1, 1)
  )) %>%
    summary(infer = TRUE) %>%
    as.data.frame()
  did_simpson$metric <- "Simpson"

  did_all <- bind_rows(did_shannon, did_simpson) %>%
    rename(p_value = p.value) %>%
    group_by(metric) %>%
    mutate(q_value = p.adjust(p_value, method = "BH")) %>%
    ungroup() %>%
    mutate(level = level_label)

  list(
    paired_df = paired_df,
    incomplete_subjects = incomplete,
    complete_subjects = complete_subjects,
    fixed_effects = fixed_effects,
    within_group = within_all,
    did_contrasts = did_all
  )
}

calc_change_scores <- function(alpha_df, level_label) {
  subj_summary <- alpha_df %>%
    group_by(subject_id) %>%
    summarise(
      n_baseline = sum(time == "baseline"),
      n_week2 = sum(time == "week2"),
      n_groups = n_distinct(group),
      .groups = "drop"
    )

  complete_subjects <- subj_summary %>%
    filter(n_baseline == 1 & n_week2 == 1 & n_groups == 1) %>%
    pull(subject_id)

  paired_df <- alpha_df %>%
    filter(subject_id %in% complete_subjects) %>%
    select(subject_id, group, time, Shannon, Simpson)

  wide <- paired_df %>%
    pivot_wider(names_from = time, values_from = c(Shannon, Simpson))

  change <- wide %>%
    mutate(
      Shannon_change = Shannon_week2 - Shannon_baseline,
      Simpson_change = Simpson_week2 - Simpson_baseline
    ) %>%
    select(subject_id, group, Shannon_change, Simpson_change)

  change_long <- change %>%
    pivot_longer(cols = c(Shannon_change, Simpson_change),
                 names_to = "metric", values_to = "change") %>%
    mutate(
      metric = if_else(metric == "Shannon_change", "Shannon", "Simpson"),
      level = level_label
    )

  change_long
}

# =============================
# Output directories
# =============================
output_dirs <- c("results", "results/figures", "results/tables", "results/logs")
for (d in output_dirs) {
  if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# =============================
# Input files
# =============================
metadata_path <- resolve_input_path(
  "data/metadata.csv",
  c("data/metadata.csv", "metadata.csv", "_THE_Metadata__wholeMicrobiome__3gr.csv")
)

species_path <- resolve_input_path(
  "data/species_abundance.csv",
  c("data/species_abundance.csv", "species_abundance.csv", "abundance_species.csv", "Abn_Species__Abundance_allMicrobiome_Species_3gr.csv")
)

genus_path <- resolve_input_path(
  "data/genus_abundance.csv",
  c("data/genus_abundance.csv", "genus_abundance.csv", "abundance_genus.csv", "Abn_Genus__Abundance_allMicrobiome_Genus_3gr.csv")
)

phylum_path <- resolve_input_path(
  "data/phylum_abundance.csv",
  c("data/phylum_abundance.csv", "phylum_abundance.csv", "abundance_phylum.csv", "Abn_Phylum__Abundance_allMicrobiome_Phylum_3gr.csv")
)

log_msg("Input files found:")
log_msg("Metadata: ", metadata_path)
log_msg("Species:  ", species_path)
log_msg("Genus:    ", genus_path)
log_msg("Phylum:   ", phylum_path)

# Alias map hook for known sample ID mismatches
alias_map <- c("2JV1" = "2JV")

# =============================
# Per-level analysis loop
# =============================
levels_info <- list(
  species = list(path = species_path, label = "Species"),
  genus = list(path = genus_path, label = "Genus"),
  phylum = list(path = phylum_path, label = "Phylum")
)

alpha_tables <- list()
summary_tables <- list()
nonparam_tables <- list()
fixed_tables <- list()
within_tables <- list()
did_tables <- list()
change_tables <- list()
paired_counts <- list()
feature_counts <- list()
remap_log <- list()
unmatched_log <- list()

for (lvl in names(levels_info)) {
  level_label <- levels_info[[lvl]]$label
  level_path <- levels_info[[lvl]]$path

  log_msg("\n--- Level: ", level_label, " ---")

  meta <- prepare_metadata(metadata_path)
  abn <- prepare_abundance_table(level_path)

  align_res <- align_metadata_and_abundance(meta, abn, alias_map)
  meta_aligned <- align_res$meta
  abn_aligned <- align_res$abn

  if (length(align_res$remapped) > 0) {
    log_msg("Remapped sample IDs (", level_label, "): ", paste(align_res$remapped, collapse = ", "))
  } else {
    log_msg("Remapped sample IDs (", level_label, "): none")
  }

  log_msg("Metadata rows: ", nrow(meta), "; Abundance sample columns: ", ncol(abn) - 1)
  log_msg("Matched samples: ", nrow(meta_aligned))
  log_msg("Unmatched metadata sample IDs: ", ifelse(length(align_res$unmatched_meta) == 0, "none", paste(align_res$unmatched_meta, collapse = ", ")))
  log_msg("Unmatched abundance sample IDs: ", ifelse(length(align_res$unmatched_abn) == 0, "none", paste(align_res$unmatched_abn, collapse = ", ")))

  remap_log[[lvl]] <- align_res$remapped
  unmatched_log[[lvl]] <- list(meta = align_res$unmatched_meta, abn = align_res$unmatched_abn)

  # Pairing checks
  pair_check <- meta_aligned %>%
    group_by(subject_id) %>%
    summarise(
      n_baseline = sum(time == "baseline"),
      n_week2 = sum(time == "week2"),
      n_groups = n_distinct(group),
      groups = paste(unique(as.character(group)), collapse = ";"),
      .groups = "drop"
    )

  incomplete <- pair_check %>%
    filter(!(n_baseline == 1 & n_week2 == 1 & n_groups == 1))

  if (nrow(incomplete) > 0) {
    log_msg("Incomplete or inconsistent subjects (", level_label, "): ")
    apply(incomplete, 1, function(row) {
      log_msg("  subject_id=", row[["subject_id"]], "; n_baseline=", row[["n_baseline"]], "; n_week2=", row[["n_week2"]], "; n_groups=", row[["n_groups"]], "; groups=", row[["groups"]])
    })
  } else {
    log_msg("All subjects are complete paired with consistent groups for ", level_label)
  }

  complete_subjects <- pair_check %>%
    filter(n_baseline == 1 & n_week2 == 1 & n_groups == 1) %>%
    pull(subject_id)
  paired_counts[[lvl]] <- length(complete_subjects)

  # Convert abundance to numeric matrix
  counts_mat <- as.matrix(abn_aligned[, -1, drop = FALSE])
  rownames(counts_mat) <- abn_aligned$feature
  mode(counts_mat) <- "numeric"

  reads_total <- colSums(counts_mat)

  # Feature filtering for alpha diversity
  filt_res <- filter_features_for_alpha(counts_mat, min_count = 10, min_prev = 0.10, lowvar_remove_prop = 0.10)
  counts_filtered <- filt_res$counts

  feature_counts[[lvl]] <- c(
    before = filt_res$n_before,
    after_prev = filt_res$n_after_prev,
    after_iqr = filt_res$n_after_iqr
  )

  log_msg("Features before filtering: ", filt_res$n_before)
  log_msg("Features after prevalence filter: ", filt_res$n_after_prev)
  log_msg("Features after IQR filter: ", filt_res$n_after_iqr)

  # Alpha metrics
  alpha_df <- compute_alpha_metrics(counts_filtered, counts_mat, meta_aligned)

  alpha_tables[[lvl]] <- alpha_df

  # Save per-sample table
  out_alpha <- file.path("results/tables", paste0("alpha_per_sample_", lvl, ".tsv"))
  write_tsv(alpha_df, out_alpha)
  log_msg("Wrote: ", out_alpha)

  # Summary statistics
  summary_df <- alpha_df %>%
    pivot_longer(cols = c(Shannon, Simpson, Observed), names_to = "metric", values_to = "value") %>%
    group_by(metric, group, time) %>%
    summarise(
      n = sum(!is.na(value)),
      mean = mean(value, na.rm = TRUE),
      sd = sd(value, na.rm = TRUE),
      median = median(value, na.rm = TRUE),
      iqr = IQR(value, na.rm = TRUE),
      min = min(value, na.rm = TRUE),
      max = max(value, na.rm = TRUE),
      .groups = "drop"
    )

  summary_tables[[lvl]] <- summary_df
  out_summary <- file.path("results/tables", paste0("alpha_summary_stats_", lvl, ".tsv"))
  write_tsv(summary_df, out_summary)
  log_msg("Wrote: ", out_summary)

  # Nonparametric tests (Shannon, Simpson only)
  nonparam_list <- list()
  for (tp in levels(alpha_df$time)) {
    for (metric in c("Shannon", "Simpson")) {
      df_tp <- alpha_df %>% filter(time == tp)
      test <- tryCatch(
        kruskal.test(df_tp[[metric]] ~ df_tp$group),
        error = function(e) NULL
      )
      if (is.null(test)) {
        row <- data.frame(
          time = as.character(tp),
          metric = metric,
          statistic = NA_real_,
          df = NA_real_,
          p_value = NA_real_,
          stringsAsFactors = FALSE
        )
      } else {
        row <- data.frame(
          time = as.character(tp),
          metric = metric,
          statistic = unname(test$statistic),
          df = unname(test$parameter),
          p_value = unname(test$p.value),
          stringsAsFactors = FALSE
        )
      }
      nonparam_list[[length(nonparam_list) + 1]] <- row
    }
  }
  nonparam_df <- bind_rows(nonparam_list)
  nonparam_tables[[lvl]] <- nonparam_df

  out_nonparam <- file.path("results/tables", paste0("alpha_nonparametric_tests_", lvl, ".tsv"))
  write_tsv(nonparam_df, out_nonparam)
  log_msg("Wrote: ", out_nonparam)

  # Mixed models
  model_res <- run_mixed_models(alpha_df, level_label)

  fixed_tables[[lvl]] <- model_res$fixed_effects
  within_tables[[lvl]] <- model_res$within_group
  did_tables[[lvl]] <- model_res$did_contrasts

  out_fixed <- file.path("results/tables", paste0("alpha_mixed_model_fixed_effects_", lvl, ".tsv"))
  out_within <- file.path("results/tables", paste0("alpha_mixed_model_contrasts_within_group_", lvl, ".tsv"))
  out_did <- file.path("results/tables", paste0("alpha_mixed_model_contrasts_DiD_", lvl, ".tsv"))

  write_tsv(model_res$fixed_effects, out_fixed)
  write_tsv(model_res$within_group, out_within)
  write_tsv(model_res$did_contrasts, out_did)

  log_msg("Wrote: ", out_fixed)
  log_msg("Wrote: ", out_within)
  log_msg("Wrote: ", out_did)

  # Change scores
  change_df <- calc_change_scores(alpha_df, level_label)
  change_tables[[lvl]] <- change_df
}

# =============================
# Combine umbrella-level tables
# =============================
alpha_all <- bind_rows(
  alpha_tables$species %>% mutate(level = "Species"),
  alpha_tables$genus %>% mutate(level = "Genus"),
  alpha_tables$phylum %>% mutate(level = "Phylum")
)

within_all <- bind_rows(within_tables$species, within_tables$genus, within_tables$phylum)

did_all <- bind_rows(did_tables$species, did_tables$genus, did_tables$phylum)

change_all <- bind_rows(change_tables$species, change_tables$genus, change_tables$phylum)

# Save change scores per subject
out_change <- "results/tables/alpha_change_scores_umbrella_per_subject.tsv"
write_tsv(change_all, out_change)
log_msg("Wrote: ", out_change)

# Save DiD q-values table
alpha_did_q <- did_all %>%
  select(level, metric, contrast, estimate, SE, df, t.ratio, p_value, q_value)

out_did_q <- "results/tables/alpha_DiD_q_values_umbrella.tsv"
write_tsv(alpha_did_q, out_did_q)
log_msg("Wrote: ", out_did_q)

# =============================
# Umbrella spaghetti plot (within-subject trajectories)
# =============================
paired_alpha <- alpha_all %>%
  group_by(level) %>%
  group_modify(~ {
    df <- .x
    subj_summary <- df %>%
      group_by(subject_id) %>%
      summarise(
        n_baseline = sum(time == "baseline"),
        n_week2 = sum(time == "week2"),
        n_groups = n_distinct(group),
        .groups = "drop"
      )
    complete_subjects <- subj_summary %>%
      filter(n_baseline == 1 & n_week2 == 1 & n_groups == 1) %>%
      pull(subject_id)
    df %>% filter(subject_id %in% complete_subjects)
  }) %>%
  ungroup()

xpos_map <- data.frame(
  group = c("H2O", "H2O", "CSEO", "CSEO", "CHX", "CHX"),
  time = c("baseline", "week2", "baseline", "week2", "baseline", "week2"),
  xpos = c(1, 2, 4, 5, 7, 8),
  xlab = c(
    "H2O\nbaseline", "H2O\nweek2",
    "CSEO\nbaseline", "CSEO\nweek2",
    "CHX\nbaseline", "CHX\nweek2"
  ),
  stringsAsFactors = FALSE
)

alpha_long <- paired_alpha %>%
  select(sample_id, subject_id, group, time, level, Shannon, Simpson) %>%
  pivot_longer(cols = c(Shannon, Simpson), names_to = "metric", values_to = "value") %>%
  mutate(
    metric = factor(metric, levels = c("Shannon", "Simpson")),
    level = factor(level, levels = c("Species", "Genus", "Phylum")),
    group = factor(group, levels = c("H2O", "CSEO", "CHX")),
    time = factor(time, levels = c("baseline", "week2"))
  ) %>%
  left_join(xpos_map, by = c("group", "time"))

# Global y ranges within each metric (fixed within metric across levels)
metric_ranges <- alpha_long %>%
  group_by(metric) %>%
  summarise(
    y_min = min(value, na.rm = TRUE),
    y_max = max(value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    y_range = pmax(y_max - y_min, 1e-6),
    y_label = y_max + 0.10 * y_range,
    y_upper = y_max + 0.18 * y_range,
    y_lower = y_min
  )

# Panel-specific y ranges (freeY)
panel_ranges_spaghetti <- alpha_long %>%
  group_by(metric, level) %>%
  summarise(
    y_min = min(value, na.rm = TRUE),
    y_max = max(value, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    y_range = pmax(y_max - y_min, 1e-6),
    y_label = y_max + 0.10 * y_range,
    y_upper = y_max + 0.18 * y_range,
    y_lower = y_min
  )

# Within-group q labels for spaghetti (fixed Y)
within_q_labels_fixed <- within_all %>%
  filter(metric %in% c("Shannon", "Simpson")) %>%
  mutate(
    group = as.character(group),
    level = factor(level, levels = c("Species", "Genus", "Phylum")),
    metric = factor(metric, levels = c("Shannon", "Simpson")),
    label = paste0("FDR ", fmt_q(q_value))
  ) %>%
  left_join(data.frame(
    group = c("H2O", "CSEO", "CHX"),
    xpos = c(1.5, 4.5, 7.5)
  ), by = "group") %>%
  left_join(metric_ranges %>% select(metric, y_label), by = "metric")

# Within-group q labels for spaghetti (free Y)
within_q_labels_free <- within_all %>%
  filter(metric %in% c("Shannon", "Simpson")) %>%
  mutate(
    group = as.character(group),
    level = factor(level, levels = c("Species", "Genus", "Phylum")),
    metric = factor(metric, levels = c("Shannon", "Simpson")),
    label = paste0("FDR ", fmt_q(q_value))
  ) %>%
  left_join(data.frame(
    group = c("H2O", "CSEO", "CHX"),
    xpos = c(1.5, 4.5, 7.5)
  ), by = "group") %>%
  left_join(panel_ranges_spaghetti %>% select(metric, level, y_label), by = c("metric", "level"))

out_label <- "results/tables/umbrella_alpha_spaghetti_q_labels.tsv"
write_tsv(within_q_labels_fixed %>% select(level, metric, group, q_value, label, xpos, y_label), out_label)
log_msg("Wrote: ", out_label)

plot_colors <- c("H2O" = "#F8766D", "CSEO" = "#00BA38", "CHX" = "#619CFF")

base_theme <- theme_bw() +
  theme(
    plot.title = element_text(face = "bold"),
    strip.background = element_rect(fill = "white"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position = "none",
    axis.text.x = element_text(
      size = 9,
      lineheight = 0.9,
      margin = margin(t = 6)
    ),
    plot.margin = margin(10, 10, 24, 14)
  )

make_spaghetti_panel <- function(metric_name, level_name, fixed_y = TRUE, title_prefix = "") {
  df_panel <- alpha_long %>% filter(metric == metric_name, level == level_name)

  means_df <- df_panel %>%
    group_by(group, time) %>%
    summarise(mean_value = mean(value, na.rm = TRUE), .groups = "drop") %>%
    left_join(xpos_map, by = c("group", "time"))

  labels_df <- if (fixed_y) {
    within_q_labels_fixed %>% filter(metric == metric_name, level == level_name)
  } else {
    within_q_labels_free %>% filter(metric == metric_name, level == level_name)
  }

  yr <- if (fixed_y) {
    metric_ranges %>% filter(metric == metric_name)
  } else {
    panel_ranges_spaghetti %>% filter(metric == metric_name, level == level_name)
  }

  p <- ggplot(df_panel, aes(x = xpos, y = value, group = subject_id, color = group)) +
    geom_vline(xintercept = c(3.5, 6.5), linetype = "dotted", color = "gray50") +
    geom_line(alpha = 0.25, linewidth = 0.4) +
    geom_point(size = 1.9, alpha = 0.7) +
    geom_line(data = means_df, aes(x = xpos, y = mean_value, group = group), inherit.aes = FALSE,
              color = "black", linewidth = 0.7) +
    geom_point(data = means_df, aes(x = xpos, y = mean_value), inherit.aes = FALSE,
               shape = 23, fill = "black", color = "black", size = 2.4) +
    geom_label(data = labels_df, aes(x = xpos, y = y_label, label = label),
               inherit.aes = FALSE, size = 3, fill = "white", color = "black",
               vjust = 0,
               label.padding = grid::unit(0.15, "lines")) +
    scale_color_manual(values = plot_colors) +
    scale_x_continuous(
      breaks = xpos_map$xpos,
      labels = xpos_map$xlab,
      expand = expansion(add = c(0, 0))
    ) +
    labs(
      title = paste0(title_prefix, level_name),
      x = NULL,
      y = "Alpha diversity"
    ) +
    base_theme +
    coord_cartesian(xlim = c(0.4, 8.6), ylim = c(yr$y_lower, yr$y_upper), clip = "off")

  p
}

make_row_header <- function(txt) {
  ggplot() +
    annotate(
      "text",
      x = 0, y = 0.5,
      label = txt,
      hjust = 0, vjust = 0.5,
      fontface = "bold",
      size = 6
    ) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), clip = "off") +
    theme_void() +
    theme(plot.margin = margin(0, 6, 0, 6))
}

# Build fixed-y within-metric umbrella figure
sp_top <- list(
  make_spaghetti_panel("Shannon", "Species", fixed_y = TRUE, title_prefix = "A  "),
  make_spaghetti_panel("Shannon", "Genus", fixed_y = TRUE, title_prefix = "B  "),
  make_spaghetti_panel("Shannon", "Phylum", fixed_y = TRUE, title_prefix = "C  ")
)

sp_bottom <- list(
  make_spaghetti_panel("Simpson", "Species", fixed_y = TRUE, title_prefix = "A  "),
  make_spaghetti_panel("Simpson", "Genus", fixed_y = TRUE, title_prefix = "B  "),
  make_spaghetti_panel("Simpson", "Phylum", fixed_y = TRUE, title_prefix = "C  ")
)

shannon_header <- make_row_header("Shannon")
simpson_header <- make_row_header("Simpson")

umbrella_fixed <- shannon_header /
  (sp_top[[1]] | sp_top[[2]] | sp_top[[3]]) /
  simpson_header /
  (sp_bottom[[1]] | sp_bottom[[2]] | sp_bottom[[3]]) +
  plot_layout(heights = c(0.08, 1, 0.08, 1)) +
  plot_annotation(
    title = "Alpha diversity (paired baseline -> week2): within-subject trajectories",
    theme = theme(plot.title = element_text(face = "bold"))
  )

out_spag_png <- "results/figures/FigS_umbrella_alpha_spaghetti_clean_fixedYwithinMetric.png"
out_spag_pdf <- "results/figures/FigS_umbrella_alpha_spaghetti_clean_fixedYwithinMetric.pdf"

ggsave(out_spag_png, umbrella_fixed, width = 16, height = 9, dpi = 300)
log_msg("Wrote: ", out_spag_png)

ggsave(out_spag_pdf, umbrella_fixed, width = 16, height = 9)
log_msg("Wrote: ", out_spag_pdf)

# Free-y version
sp_top_free <- list(
  make_spaghetti_panel("Shannon", "Species", fixed_y = FALSE, title_prefix = "A  "),
  make_spaghetti_panel("Shannon", "Genus", fixed_y = FALSE, title_prefix = "B  "),
  make_spaghetti_panel("Shannon", "Phylum", fixed_y = FALSE, title_prefix = "C  ")
)

sp_bottom_free <- list(
  make_spaghetti_panel("Simpson", "Species", fixed_y = FALSE, title_prefix = "A  "),
  make_spaghetti_panel("Simpson", "Genus", fixed_y = FALSE, title_prefix = "B  "),
  make_spaghetti_panel("Simpson", "Phylum", fixed_y = FALSE, title_prefix = "C  ")
)

umbrella_free <- shannon_header /
  (sp_top_free[[1]] | sp_top_free[[2]] | sp_top_free[[3]]) /
  simpson_header /
  (sp_bottom_free[[1]] | sp_bottom_free[[2]] | sp_bottom_free[[3]]) +
  plot_layout(heights = c(0.08, 1, 0.08, 1)) +
  plot_annotation(
    title = "Alpha diversity (paired baseline -> week2): within-subject trajectories",
    theme = theme(plot.title = element_text(face = "bold"))
  )

out_spag_png_free <- "results/figures/FigS_umbrella_alpha_spaghetti_clean_freeY.png"
out_spag_pdf_free <- "results/figures/FigS_umbrella_alpha_spaghetti_clean_freeY.pdf"

ggsave(out_spag_png_free, umbrella_free, width = 16, height = 9, dpi = 300)
log_msg("Wrote: ", out_spag_png_free)

ggsave(out_spag_pdf_free, umbrella_free, width = 16, height = 9)
log_msg("Wrote: ", out_spag_pdf_free)

# =============================
# Umbrella change-score plot
# =============================
change_plot_df <- change_all %>%
  mutate(
    group = factor(group, levels = c("H2O", "CSEO", "CHX")),
    level = factor(level, levels = c("Species", "Genus", "Phylum")),
    metric = factor(metric, levels = c("Shannon", "Simpson"))
  )

# DiD q-value labels for change score plot
change_q_labels <- did_all %>%
  filter(metric %in% c("Shannon", "Simpson")) %>%
  mutate(
    level = factor(level, levels = c("Species", "Genus", "Phylum")),
    metric = factor(metric, levels = c("Shannon", "Simpson")),
    group = if_else(contrast == "CSEO_vs_H2O", "CSEO", "CHX"),
    label = fmt_q(q_value)
  ) %>%
  select(level, metric, group, q_value, label)

# Compute label y-positions per panel
panel_ranges <- change_plot_df %>%
  group_by(metric, level) %>%
  summarise(
    y_min = min(change, na.rm = TRUE),
    y_max = max(change, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(y_range = y_max - y_min,
         y_label = y_max + 0.10 * y_range)

change_q_labels <- change_q_labels %>%
  left_join(panel_ranges %>% select(metric, level, y_label), by = c("metric", "level"))

change_q_labels <- change_q_labels %>%
  mutate(xpos = if_else(group == "CSEO", 2, 3))

change_plot <- ggplot(change_plot_df, aes(x = group, y = change, color = group)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray40") +
  geom_boxplot(outlier.shape = NA, alpha = 0.2, width = 0.6) +
  geom_jitter(width = 0.15, size = 1.6, alpha = 0.7) +
  stat_summary(fun = mean, geom = "point", shape = 23, fill = "black", color = "black", size = 2.4) +
  geom_text(data = change_q_labels, aes(x = group, y = y_label, label = label),
            inherit.aes = FALSE, size = 3) +
  facet_grid(rows = vars(metric), cols = vars(level), scales = "free_y") +
  scale_color_manual(values = plot_colors) +
  labs(
    title = "Alpha diversity change scores (week2 - baseline)",
    subtitle = "Labels: DiD vs H2O control (FDR q); * q < 0.05",
    x = NULL,
    y = "Change score (week2 - baseline)"
  ) +
  theme_bw() +
  theme(
    plot.title = element_text(face = "bold"),
    strip.background = element_rect(fill = "white"),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    plot.margin = margin(6, 6, 6, 6)
  )

out_change_png <- "results/figures/Fig1_alpha_change_scores_umbrella_species_genus_phylum.png"
out_change_pdf <- "results/figures/Fig1_alpha_change_scores_umbrella_species_genus_phylum.pdf"

ggsave(out_change_png, change_plot, width = 12, height = 7, dpi = 300)
log_msg("Wrote: ", out_change_png)

ggsave(out_change_pdf, change_plot, width = 12, height = 7)
log_msg("Wrote: ", out_change_pdf)

# =============================
# Summary log
# =============================
log_msg("\nSummary:")
for (lvl in names(levels_info)) {
  log_msg("Level ", levels_info[[lvl]]$label, ": matched samples = ", nrow(alpha_tables[[lvl]]))
  log_msg("Level ", levels_info[[lvl]]$label, ": complete paired subjects = ", paired_counts[[lvl]])
  log_msg("Level ", levels_info[[lvl]]$label, ": feature counts (before/prev/iqr) = ",
          feature_counts[[lvl]]["before"], "/", feature_counts[[lvl]]["after_prev"], "/", feature_counts[[lvl]]["after_iqr"])
}

log_path <- "results/logs/run_summary_alpha_umbrella.txt"
log_msg("Run summary saved to: ", log_path)
writeLines(log_lines, log_path)
