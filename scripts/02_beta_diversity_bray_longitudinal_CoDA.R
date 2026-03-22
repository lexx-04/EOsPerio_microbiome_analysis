#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(data.table)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(tibble)
  library(readr)
  library(vegan)
  library(ggplot2)
  library(patchwork)
  library(scales)
  library(grid)
})

set.seed(1)

# -----------------------------
# User-adjustable parameters
# -----------------------------
min_count <- 10
min_prev <- 0.10
lowvar_remove_prop <- 0.10
permutations_n <- 9999

# Colors and shapes
group_colors <- c(H2O = "#1B9E77", CSEO = "#D95F02", CHX = "#7570B3")
time_shapes <- c(baseline = 16, week2 = 17)

# Output directories
dir.create("results", showWarnings = FALSE, recursive = TRUE)
dir.create(file.path("results", "figures"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path("results", "tables"), showWarnings = FALSE, recursive = TRUE)
dir.create(file.path("results", "logs"), showWarnings = FALSE, recursive = TRUE)

log_file <- file.path("results", "logs", "run_summary_beta_umbrella_aitchison.txt")
if (file.exists(log_file)) {
  file.remove(log_file)
}
cat("Beta-diversity umbrella pipeline run summary\n", file = log_file)

log_msg <- function(...) {
  msg <- paste0(...)
  cat(msg, "\n", file = log_file, append = TRUE)
  message(msg)
}

log_msg("Run started: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))

# -----------------------------
# Helper functions
# -----------------------------
clean_sample_id <- function(x) {
  x <- as.character(x)
  x <- str_trim(x)
  x <- str_replace(x, "^X(?=\\d)", "")
  x
}

fmt_q <- function(q) {
  if (is.na(q)) {
    return("q=NA")
  }
  if (q < 0.001) {
    return("q<0.001*")
  }
  label <- paste0("q=", formatC(q, format = "f", digits = 3))
  if (q < 0.05) {
    label <- paste0(label, "*")
  }
  label
}

fmt_q_long <- function(q) {
  if (is.na(q)) {
    return("FDR q = NA")
  }
  if (q < 0.001) {
    return("FDR q < 0.001*")
  }
  label <- paste0("FDR q = ", formatC(q, format = "f", digits = 3))
  if (q < 0.05) {
    label <- paste0(label, "*")
  }
  label
}

fmt_p <- function(p) {
  if (is.na(p)) {
    return("p = NA")
  }
  if (p < 0.001) {
    return("p < 0.001*")
  }
  label <- paste0("p = ", formatC(p, format = "f", digits = 3))
  if (p < 0.05) {
    label <- paste0(label, "*")
  }
  label
}

resolve_input_path <- function(candidates, label) {
  for (p in candidates) {
    if (file.exists(p)) {
      log_msg("Input file for ", label, ": ", p)
      return(p)
    }
  }
  stop("No input file found for ", label, ". Tried: ", paste(candidates, collapse = ", "))
}

prepare_metadata <- function(path) {
  meta <- readr::read_csv(path, show_col_types = FALSE)
  if (ncol(meta) < 4) {
    stop("Metadata must contain sample_id, SubjectID, Group, Time.")
  }
  names(meta)[1] <- "sample_id"
  required <- c("sample_id", "SubjectID", "Group", "Time")
  missing <- setdiff(required, names(meta))
  if (length(missing) > 0) {
    stop("Metadata is missing required columns: ", paste(missing, collapse = ", "))
  }
  meta <- meta %>%
    mutate(
      sample_id = clean_sample_id(sample_id),
      SubjectID = str_trim(as.character(SubjectID)),
      Group = str_trim(as.character(Group)),
      Time = str_trim(as.character(Time))
    ) %>%
    mutate(
      Time = str_replace_all(Time, "\\s+", ""),
      Time = tolower(Time)
    )

  bad_time <- setdiff(unique(meta$Time), c("baseline", "week2"))
  if (length(bad_time) > 0) {
    stop("Unexpected Time values after standardization: ", paste(bad_time, collapse = ", "))
  }

  bad_group <- setdiff(unique(meta$Group), c("H2O", "CSEO", "CHX"))
  if (length(bad_group) > 0) {
    stop("Unexpected Group values: ", paste(bad_group, collapse = ", "))
  }

  meta <- meta %>%
    mutate(
      Group = factor(Group, levels = c("H2O", "CSEO", "CHX")),
      Time = factor(Time, levels = c("baseline", "week2")),
      subject_id = as.character(SubjectID),
      group = as.character(Group),
      time = as.character(Time)
    )

  if (any(is.na(meta$Group)) || any(is.na(meta$Time))) {
    stop("Group or Time contains NA after standardization.")
  }

  meta
}

prepare_abundance_table <- function(path) {
  abn <- readr::read_csv(path, show_col_types = FALSE)
  if (ncol(abn) < 2) {
    stop("Abundance table must contain a feature column and sample columns.")
  }
  names(abn)[1] <- "feature"
  abn$feature <- str_trim(as.character(abn$feature))
  sample_cols <- names(abn)[-1]
  normalized_sample_ids <- clean_sample_id(sample_cols)
  names(abn)[-1] <- normalized_sample_ids
  abn
}

apply_alias_map <- function(ids, alias_map, source_label = "") {
  if (length(alias_map) == 0) {
    return(list(ids = ids, remapped = tibble(source = character(0), from = character(0), to = character(0))))
  }
  ids_new <- ids
  hit <- ids %in% names(alias_map)
  if (any(hit)) {
    ids_new[hit] <- unname(alias_map[ids[hit]])
    remapped <- tibble(
      source = source_label,
      from = ids[hit],
      to = ids_new[hit]
    )
  } else {
    remapped <- tibble(source = character(0), from = character(0), to = character(0))
  }
  list(ids = ids_new, remapped = remapped)
}

align_metadata_and_abundance <- function(meta, abn, alias_map, level_label) {
  meta_alias <- apply_alias_map(meta$sample_id, alias_map, "metadata")
  meta$sample_id <- meta_alias$ids

  abn_alias <- apply_alias_map(names(abn)[-1], alias_map, "abundance")
  names(abn)[-1] <- abn_alias$ids

  remapped <- bind_rows(meta_alias$remapped, abn_alias$remapped)
  if (nrow(remapped) > 0) {
    log_msg("[", level_label, "] Remapped sample IDs:")
    for (i in seq_len(nrow(remapped))) {
      log_msg("  ", remapped$source[i], ": ", remapped$from[i], " -> ", remapped$to[i])
    }
  } else {
    log_msg("[", level_label, "] Remapped sample IDs: none")
  }

  if (any(duplicated(meta$sample_id))) {
    stop("[", level_label, "] Duplicate sample IDs in metadata after cleaning/alias mapping.")
  }
  if (any(duplicated(names(abn)[-1]))) {
    stop("[", level_label, "] Duplicate sample IDs in abundance after cleaning/alias mapping.")
  }

  meta_ids <- meta$sample_id
  abn_ids <- names(abn)[-1]

  matched <- intersect(meta_ids, abn_ids)
  unmatched_meta <- setdiff(meta_ids, abn_ids)
  unmatched_abn <- setdiff(abn_ids, meta_ids)

  log_msg("[", level_label, "] Metadata rows: ", nrow(meta))
  log_msg("[", level_label, "] Abundance sample columns: ", length(abn_ids))
  log_msg("[", level_label, "] Matched samples: ", length(matched))

  if (length(unmatched_meta) > 0) {
    log_msg("[", level_label, "] Unmatched metadata IDs: ", paste(unmatched_meta, collapse = ", "))
  } else {
    log_msg("[", level_label, "] Unmatched metadata IDs: none")
  }

  if (length(unmatched_abn) > 0) {
    log_msg("[", level_label, "] Unmatched abundance IDs: ", paste(unmatched_abn, collapse = ", "))
  } else {
    log_msg("[", level_label, "] Unmatched abundance IDs: none")
  }

  if (length(matched) < 2) {
    stop("[", level_label, "] Fewer than 2 matched samples after alignment.")
  }

  meta2 <- meta %>% filter(sample_id %in% matched)
  abn2 <- abn[, c("feature", meta2$sample_id), drop = FALSE]

  list(
    meta = meta2,
    abn = abn2,
    matched_ids = meta2$sample_id,
    unmatched_meta = unmatched_meta,
    unmatched_abn = unmatched_abn,
    remapped = remapped
  )
}

filter_features_for_beta <- function(counts, min_count, min_prev, lowvar_remove_prop) {
  n_samples <- ncol(counts)
  features_before <- nrow(counts)

  prev_counts <- rowSums(counts >= min_count, na.rm = TRUE)
  keep_prev <- prev_counts >= (min_prev * n_samples)
  counts_prev <- counts[keep_prev, , drop = FALSE]
  features_after_prev <- nrow(counts_prev)

  col_sums <- colSums(counts_prev, na.rm = TRUE)
  col_sums[col_sums == 0] <- NA_real_
  rel <- sweep(counts_prev, 2, col_sums, "/")
  rel[is.na(rel)] <- 0

  iqr_vals <- apply(rel, 1, IQR, na.rm = TRUE)
  cutoff <- as.numeric(stats::quantile(iqr_vals, probs = lowvar_remove_prop, na.rm = TRUE, names = FALSE))
  keep_iqr <- iqr_vals > cutoff
  counts_filt <- counts_prev[keep_iqr, , drop = FALSE]
  features_after_iqr <- nrow(counts_filt)

  if (features_after_iqr < 2) {
    stop("Filtering left fewer than 2 features. Adjust filtering thresholds.")
  }

  list(
    counts_filt = counts_filt,
    features_before = features_before,
    features_after_prev = features_after_prev,
    features_after_iqr = features_after_iqr
  )
}

compute_bray_pcoa <- function(counts_filt) {
  counts_samp <- t(counts_filt)
  pseudocount <- min(counts_samp[counts_samp > 0], na.rm = TRUE) / 2
  if (!is.finite(pseudocount) || pseudocount <= 0) pseudocount <- 1e-6
  counts_pseudo <- counts_samp + pseudocount
  rel_samp <- t(apply(counts_pseudo, 1, function(x) log(x) - mean(log(x))))

  bray <- vegan::vegdist(rel_samp, method = "euclidean")
  pcoa <- cmdscale(bray, k = 2, eig = TRUE)
  eig <- pcoa$eig
  eig_pos <- eig[eig > 0]
  denom <- sum(eig_pos)
  pct1 <- ifelse(denom > 0, 100 * eig[1] / denom, NA_real_)
  pct2 <- ifelse(denom > 0, 100 * eig[2] / denom, NA_real_)

  list(
    rel_samp = rel_samp,
    bray = bray,
    pcoa = pcoa,
    pct_var = c(pct1, pct2)
  )
}

run_permanova_by_time <- function(rel_samp, meta, permutations_n, level_key) {
  perm_rows <- list()
  disp_rows <- list()
  for (tp in c("baseline", "week2")) {
    meta_sub <- meta %>% filter(time == tp)
    if (nrow(meta_sub) < 3 || length(unique(meta_sub$group)) < 2) {
      perm_rows[[tp]] <- tibble(
        level = level_key,
        time = tp,
        pseudoF = NA_real_,
        R2 = NA_real_,
        p_value = NA_real_,
        permutations = permutations_n
      )
      disp_rows[[tp]] <- tibble(
        level = level_key,
        time = tp,
        F_value = NA_real_,
        p_value = NA_real_
      )
      next
    }
    rel_sub <- rel_samp[meta_sub$sample_id, , drop = FALSE]
    dist_sub <- vegan::vegdist(rel_sub, method = "euclidean")
    ad <- vegan::adonis2(dist_sub ~ group, data = meta_sub, permutations = permutations_n)
    ad_df <- as.data.frame(ad)
    perm_rows[[tp]] <- tibble(
      level = level_key,
      time = tp,
      pseudoF = ad_df$F[1],
      R2 = ad_df$R2[1],
      p_value = ad_df$`Pr(>F)`[1],
      permutations = permutations_n
    )

    bd <- vegan::betadisper(dist_sub, meta_sub$group)
    bd_anova <- anova(bd)
    disp_rows[[tp]] <- tibble(
      level = level_key,
      time = tp,
      F_value = bd_anova$`F value`[1],
      p_value = bd_anova$`Pr(>F)`[1]
    )
  }

  list(
    permanova = bind_rows(perm_rows),
    dispersion = bind_rows(disp_rows)
  )
}

run_within_group_time_permanova <- function(rel_samp, meta_paired, permutations_n, level_key) {
  group_levels <- c("H2O", "CSEO", "CHX")
  rows <- lapply(group_levels, function(g) {
    meta_g <- meta_paired %>% filter(group == g)
    n_subjects <- length(unique(meta_g$subject_id))
    n_samples <- nrow(meta_g)
    if (n_subjects < 2 || n_samples < 4) {
      return(tibble(
        level = level_key,
        group = g,
        pseudoF = NA_real_,
        R2 = NA_real_,
        p_value = NA_real_,
        permutations = permutations_n,
        n_subjects = n_subjects,
        n_samples = n_samples
      ))
    }
    rel_g <- rel_samp[meta_g$sample_id, , drop = FALSE]
    dist_g <- vegan::vegdist(rel_g, method = "euclidean")
    ad <- vegan::adonis2(dist_g ~ time, data = meta_g, permutations = permutations_n, strata = meta_g$subject_id)
    ad_df <- as.data.frame(ad)
    tibble(
      level = level_key,
      group = g,
      pseudoF = ad_df$F[1],
      R2 = ad_df$R2[1],
      p_value = ad_df$`Pr(>F)`[1],
      permutations = permutations_n,
      n_subjects = n_subjects,
      n_samples = n_samples
    )
  })

  res <- bind_rows(rows)
  res$q_value <- p.adjust(res$p_value, method = "BH")
  res
}

calc_within_subject_bray_change <- function(bray, meta_paired, level_key) {
  if (nrow(meta_paired) == 0) {
    return(tibble(
      subject_id = character(0),
      group = character(0),
      sample_baseline = character(0),
      sample_week2 = character(0),
      bray_change = numeric(0),
      level = character(0)
    ))
  }

  dist_mat <- as.matrix(bray)
  pairs <- meta_paired %>%
    group_by(subject_id, group) %>%
    summarise(
      sample_baseline = sample_id[time == "baseline"][1],
      sample_week2 = sample_id[time == "week2"][1],
      .groups = "drop"
    )

  pairs$bray_change <- mapply(
    function(a, b) dist_mat[a, b],
    pairs$sample_baseline,
    pairs$sample_week2
  )
  pairs$level <- level_key
  pairs
}

write_tsv_logged <- function(df, path) {
  readr::write_tsv(df, path)
  log_msg("Wrote: ", path)
  path
}

save_plot_logged <- function(plot, path, width, height, dpi = 300) {
  ggsave(path, plot = plot, width = width, height = height, dpi = dpi)
  log_msg("Wrote: ", path)
  path
}

# -----------------------------
# Input paths
# -----------------------------
metadata_path <- resolve_input_path(
  c(
    "data/metadata.csv",
    "input/_THE_Metadata__wholeMicrobiome__3gr.csv",
    "_THE_Metadata__wholeMicrobiome__3gr.csv",
    "input/metadata.csv",
    "metadata.csv"
  ),
  "metadata"
)

species_path <- resolve_input_path(
  c(
    "data/species_abundance.csv",
    "species_abundance.csv",
    "input/Abn_Species__Abundance_allMicrobiome_Species_3gr.csv",
    "Abn_Species__Abundance_allMicrobiome_Species_3gr.csv",
    "input/abundance_species.csv",
    "abundance_species.csv"
  ),
  "species abundance"
)

genus_path <- resolve_input_path(
  c(
    "data/genus_abundance.csv",
    "genus_abundance.csv",
    "input/Abn_Genus__Abundance_allMicrobiome_Genus_3gr.csv",
    "Abn_Genus__Abundance_allMicrobiome_Genus_3gr.csv",
    "input/abundance_genus.csv",
    "abundance_genus.csv"
  ),
  "genus abundance"
)

phylum_path <- resolve_input_path(
  c(
    "data/phylum_abundance.csv",
    "phylum_abundance.csv",
    "input/Abn_Phylum__Abundance_allMicrobiome_Phylum_3gr.csv",
    "Abn_Phylum__Abundance_allMicrobiome_Phylum_3gr.csv",
    "input/abundance_phylum.csv",
    "abundance_phylum.csv"
  ),
  "phylum abundance"
)

# Manual alias map hook for sample IDs
alias_map <- c(
  "2JV1" = "2JV"
)

if (length(alias_map) > 0) {
  log_msg("Alias map entries: ", paste(names(alias_map), "->", alias_map, collapse = ", "))
} else {
  log_msg("Alias map entries: none")
}

# -----------------------------
# Metadata
# -----------------------------
meta_base <- prepare_metadata(metadata_path)

# -----------------------------
# Per-level analysis loop
# -----------------------------
level_info <- list(
  species = list(key = "species", label = "Species", path = species_path),
  genus = list(key = "genus", label = "Genus", path = genus_path),
  phylum = list(key = "phylum", label = "Phylum", path = phylum_path)
)

results <- list()

for (lvl in names(level_info)) {
  info <- level_info[[lvl]]
  log_msg("---- Level: ", info$label, " ----")

  abn_raw <- prepare_abundance_table(info$path)

  aligned <- align_metadata_and_abundance(meta_base, abn_raw, alias_map, info$label)
  meta <- aligned$meta
  abn <- aligned$abn

  counts <- as.matrix(abn[, -1, drop = FALSE])
  rownames(counts) <- abn$feature
  storage.mode(counts) <- "numeric"
  if (any(is.na(counts))) {
    log_msg("[", info$label, "] Warning: NA values detected in count matrix after conversion.")
  }
  reads_total <- colSums(counts, na.rm = TRUE)

  filt <- filter_features_for_beta(counts, min_count, min_prev, lowvar_remove_prop)
  counts_filt <- filt$counts_filt
  reads_filtered <- colSums(counts_filt, na.rm = TRUE)

  log_msg("[", info$label, "] Features before filtering: ", filt$features_before)
  log_msg("[", info$label, "] Features after prevalence filter: ", filt$features_after_prev)
  log_msg("[", info$label, "] Features after IQR filter: ", filt$features_after_iqr)

  bray_res <- compute_bray_pcoa(counts_filt)
  rel_samp <- bray_res$rel_samp
  bray <- bray_res$bray
  pcoa <- bray_res$pcoa
  pct_var <- bray_res$pct_var

  pcoa_points <- as.data.frame(pcoa$points[, 1:2, drop = FALSE])
  colnames(pcoa_points) <- c("PCoA1", "PCoA2")
  pcoa_points$sample_id <- rownames(pcoa_points)

  scores <- meta %>%
    select(sample_id, subject_id, group, time) %>%
    left_join(pcoa_points, by = "sample_id") %>%
    mutate(
      reads_total = reads_total[sample_id],
      reads_filtered = reads_filtered[sample_id],
      level = info$key,
      group = factor(group, levels = c("H2O", "CSEO", "CHX")),
      time = factor(time, levels = c("baseline", "week2"))
    )

  var_tbl <- tibble(
    level = info$key,
    pct_var_PCoA1 = pct_var[1],
    pct_var_PCoA2 = pct_var[2]
  )

  centroids <- scores %>%
    group_by(group, time) %>%
    summarise(
      PCoA1 = mean(PCoA1, na.rm = TRUE),
      PCoA2 = mean(PCoA2, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(level = info$key)

  scores_path <- file.path("results", "tables", paste0("beta_pcoa_scores_", info$key, ".tsv"))
  var_path <- file.path("results", "tables", paste0("beta_pcoa_variance_explained_", info$key, ".tsv"))
  cent_path <- file.path("results", "tables", paste0("beta_pcoa_centroids_", info$key, ".tsv"))
  write_tsv_logged(scores, scores_path)
  write_tsv_logged(var_tbl, var_path)
  write_tsv_logged(centroids, cent_path)

  by_time <- run_permanova_by_time(rel_samp, meta, permutations_n, info$key)
  perm_path <- file.path("results", "tables", paste0("beta_permanova_by_time_", info$key, ".tsv"))
  disp_path <- file.path("results", "tables", paste0("beta_dispersion_by_time_", info$key, ".tsv"))
  write_tsv_logged(by_time$permanova, perm_path)
  write_tsv_logged(by_time$dispersion, disp_path)

  pair_qc <- meta %>%
    group_by(subject_id) %>%
    summarise(
      n_baseline = sum(time == "baseline"),
      n_week2 = sum(time == "week2"),
      n_groups = n_distinct(group),
      groups = paste(unique(group), collapse = ";"),
      is_complete_pair = (n_baseline == 1 & n_week2 == 1 & n_groups == 1),
      .groups = "drop"
    )

  complete_subjects <- pair_qc %>% filter(is_complete_pair) %>% pull(subject_id)
  meta_paired <- meta %>% filter(subject_id %in% complete_subjects)

  log_msg("[", info$label, "] Complete paired subjects: ", length(complete_subjects))

  pair_qc_path <- file.path("results", "tables", paste0("beta_subject_pairing_qc_", info$key, ".tsv"))
  write_tsv_logged(pair_qc, pair_qc_path)

  within_group <- run_within_group_time_permanova(rel_samp, meta_paired, permutations_n, info$key)
  within_path <- file.path("results", "tables", paste0("beta_within_group_time_", info$key, ".tsv"))
  write_tsv_logged(within_group, within_path)

  pairs <- calc_within_subject_bray_change(bray, meta_paired, info$key)
  pairs_path <- file.path("results", "tables", paste0("beta_within_subject_distance_", info$key, ".tsv"))
  write_tsv_logged(pairs, pairs_path)

  global_kw_p <- NA_real_
  if (nrow(pairs) > 1 && length(unique(pairs$group)) >= 2) {
    global_kw_p <- kruskal.test(bray_change ~ group, data = pairs)$p.value
  }

  contrast_tbl <- tibble(
    contrast = c("CSEO vs H2O", "CHX vs H2O"),
    trt = c("CSEO", "CHX"),
    ctrl = c("H2O", "H2O")
  ) %>%
    rowwise() %>%
    mutate(
      p_value = {
        d <- pairs %>% filter(group %in% c(trt, ctrl))
        if (nrow(d) < 2 || length(unique(d$group)) < 2) {
          NA_real_
        } else {
          wilcox.test(bray_change ~ group, data = d, exact = FALSE)$p.value
        }
      }
    ) %>%
    ungroup() %>%
    mutate(
      q_value = p.adjust(p_value, method = "BH"),
      level = info$key,
      global_kw_p = global_kw_p
    ) %>%
    select(level, global_kw_p, contrast, trt, ctrl, p_value, q_value)

  change_tests_path <- file.path("results", "tables", paste0("beta_change_tests_", info$key, ".tsv"))
  write_tsv_logged(contrast_tbl, change_tests_path)

  if (nrow(pairs) > 0) {
    change_summary <- pairs %>%
      group_by(group) %>%
      summarise(
        n = n(),
        mean = mean(bray_change, na.rm = TRUE),
        sd = sd(bray_change, na.rm = TRUE),
        median = median(bray_change, na.rm = TRUE),
        iqr = IQR(bray_change, na.rm = TRUE),
        min = min(bray_change, na.rm = TRUE),
        max = max(bray_change, na.rm = TRUE),
        .groups = "drop"
      ) %>%
      mutate(level = info$key)
  } else {
    change_summary <- tibble(
      level = character(0),
      group = character(0),
      n = integer(0),
      mean = numeric(0),
      sd = numeric(0),
      median = numeric(0),
      iqr = numeric(0),
      min = numeric(0),
      max = numeric(0)
    )
  }

  change_summary_path <- file.path("results", "tables", paste0("beta_change_summary_stats_", info$key, ".tsv"))
  write_tsv_logged(change_summary, change_summary_path)

  qc_tbl <- tibble(
    level = info$key,
    total_metadata_rows = nrow(meta_base),
    total_abundance_sample_columns = ncol(abn_raw) - 1,
    matched_samples = length(aligned$matched_ids),
    complete_paired_subjects = length(complete_subjects),
    unmatched_metadata_ids = ifelse(length(aligned$unmatched_meta) == 0, "none", paste(aligned$unmatched_meta, collapse = ";")),
    unmatched_abundance_ids = ifelse(length(aligned$unmatched_abn) == 0, "none", paste(aligned$unmatched_abn, collapse = ";")),
    features_before_filter = filt$features_before,
    features_after_prevalence = filt$features_after_prev,
    features_after_iqr = filt$features_after_iqr
  )

  qc_path <- file.path("results", "tables", paste0("beta_qc_", info$key, ".tsv"))
  write_tsv_logged(qc_tbl, qc_path)

  results[[info$key]] <- list(
    scores = scores,
    centroids = centroids,
    var = var_tbl,
    by_time_perm = by_time$permanova,
    by_time_disp = by_time$dispersion,
    within_group = within_group,
    pairs = pairs,
    change_tests = contrast_tbl,
    change_summary = change_summary,
    pair_qc = pair_qc,
    qc = qc_tbl,
    complete_subjects = complete_subjects
  )
}

# -----------------------------
# Umbrella tables
# -----------------------------
change_umbrella <- bind_rows(lapply(results, `[[`, "pairs"))
labels_umbrella <- bind_rows(lapply(results, `[[`, "change_tests"))

change_umbrella_path <- file.path("results", "tables", "beta_change_magnitude_umbrella_per_subject.tsv")
labels_umbrella_path <- file.path("results", "tables", "beta_change_magnitude_umbrella_labels.tsv")
write_tsv_logged(change_umbrella, change_umbrella_path)
write_tsv_logged(labels_umbrella, labels_umbrella_path)

scores_umbrella <- bind_rows(lapply(results, `[[`, "scores"))
centroids_umbrella <- bind_rows(lapply(results, `[[`, "centroids"))
within_group_umbrella <- bind_rows(lapply(results, `[[`, "within_group"))
var_umbrella <- bind_rows(lapply(results, `[[`, "var"))

scores_umbrella_path <- file.path("results", "tables", "beta_pcoa_scores_umbrella.tsv")
centroids_umbrella_path <- file.path("results", "tables", "beta_pcoa_centroids_umbrella.tsv")
within_group_umbrella_path <- file.path("results", "tables", "beta_within_group_time_umbrella.tsv")
write_tsv_logged(scores_umbrella, scores_umbrella_path)
write_tsv_logged(centroids_umbrella, centroids_umbrella_path)
write_tsv_logged(within_group_umbrella, within_group_umbrella_path)

# -----------------------------
# Umbrella Figure 1: Change magnitude (MAIN)
# -----------------------------
plot_change_panel <- function(df_level, lbl_level, panel_title, y_lower, y_upper, y_label = NULL) {
  if (nrow(df_level) == 0) {
    return(
      ggplot() +
        theme_classic() +
        labs(title = panel_title, x = NULL, y = y_label) +
        annotate("text", x = 1, y = 0, label = "No data") +
        theme(plot.title = element_text(face = "bold"))
    )
  }

  kw_p <- unique(lbl_level$global_kw_p)
  kw_p <- if (length(kw_p) == 0) NA_real_ else kw_p[1]
  kw_label <- paste("Kruskal\u2013Wallis", fmt_p(kw_p))

  q_cseo <- lbl_level %>% filter(trt == "CSEO") %>% pull(q_value)
  q_chx <- lbl_level %>% filter(trt == "CHX") %>% pull(q_value)
  q_cseo <- if (length(q_cseo) == 0) NA_real_ else q_cseo[1]
  q_chx <- if (length(q_chx) == 0) NA_real_ else q_chx[1]

  y_range <- y_upper - y_lower
  kw_y <- y_upper - 0.06 * y_range
  q_y <- y_upper - 0.02 * y_range

  ggplot(df_level, aes(x = group, y = bray_change)) +
    geom_boxplot(outlier.shape = NA, fill = NA, linewidth = 0.8, color = "black") +
    geom_jitter(aes(color = group), width = 0.10, size = 2.2, alpha = 0.85) +
    stat_summary(fun = mean, geom = "point", shape = 18, size = 3.2, color = "black") +
    annotate("text", x = 1, y = kw_y, label = kw_label, hjust = 0, size = 3.2) +
    annotate("text", x = 2, y = q_y, label = fmt_q(q_cseo), hjust = 0.5, size = 3.2) +
    annotate("text", x = 3, y = q_y, label = fmt_q(q_chx), hjust = 0.5, size = 3.2) +
    scale_color_manual(values = group_colors) +
    scale_x_discrete(drop = FALSE) +
    coord_cartesian(ylim = c(y_lower, y_upper), clip = "off") +
    labs(title = panel_title, x = NULL, y = y_label) +
    theme_classic() +
    theme(
      plot.title = element_text(face = "bold"),
      legend.position = "none",
      plot.margin = margin(6, 20, 6, 6)
    )
}

change_umbrella$group <- factor(change_umbrella$group, levels = c("H2O", "CSEO", "CHX"))

y_max <- max(change_umbrella$bray_change, na.rm = TRUE)
y_min <- min(change_umbrella$bray_change, na.rm = TRUE)
if (!is.finite(y_max)) y_max <- 0
if (!is.finite(y_min)) y_min <- 0
y_upper <- y_max + 0.18 * max(y_max, 1e-6)
y_lower <- min(0, y_min - 0.02 * max(y_max, 1e-6))

p_change_species <- plot_change_panel(
  change_umbrella %>% filter(level == "species"),
  labels_umbrella %>% filter(level == "species"),
  "A  Species",
  y_lower,
  y_upper,
  y_label = "Aitchison distance (baseline vs week2)"
)

p_change_genus <- plot_change_panel(
  change_umbrella %>% filter(level == "genus"),
  labels_umbrella %>% filter(level == "genus"),
  "B  Genus",
  y_lower,
  y_upper
)

p_change_phylum <- plot_change_panel(
  change_umbrella %>% filter(level == "phylum"),
  labels_umbrella %>% filter(level == "phylum"),
  "C  Phylum",
  y_lower,
  y_upper
)

fig1 <- p_change_species + p_change_genus + p_change_phylum +
  plot_layout(nrow = 1) +
  plot_annotation(
    title = "Beta diversity change magnitude (Aitchison baseline vs week2)",
    subtitle = "Each point is one subject\u2019s within-subject Aitchison distance; labels are H2O-referenced FDR q-values",
    theme = theme(plot.title = element_text(face = "bold"))
  )

save_plot_logged(
  fig1,
  file.path("results", "figures", "Fig1_beta_change_magnitude_umbrella_species_genus_phylum.png"),
  width = 12,
  height = 4.5
)
save_plot_logged(
  fig1,
  file.path("results", "figures", "Fig1_beta_change_magnitude_umbrella_species_genus_phylum.pdf"),
  width = 12,
  height = 4.5
)

# -----------------------------
# Umbrella Figure 2: PCoA trajectories (SUPPORTIVE)
# -----------------------------
plot_pcoa_panel <- function(level_key, panel_title) {
  df <- scores_umbrella %>% filter(level == level_key)
  cent <- centroids_umbrella %>% filter(level == level_key)
  complete_subjects <- results[[level_key]]$complete_subjects
  paired_scores <- df %>% filter(subject_id %in% complete_subjects)

  var_row <- var_umbrella %>% filter(level == level_key)
  xlab <- if (nrow(var_row) == 1 && !is.na(var_row$pct_var_PCoA1)) {
    paste0("PCoA1 (", formatC(var_row$pct_var_PCoA1, format = "f", digits = 1), "%)")
  } else {
    "PCoA1"
  }
  ylab <- if (nrow(var_row) == 1 && !is.na(var_row$pct_var_PCoA2)) {
    paste0("PCoA2 (", formatC(var_row$pct_var_PCoA2, format = "f", digits = 1), "%)")
  } else {
    "PCoA2"
  }

  within_df <- tibble(group = c("H2O", "CSEO", "CHX")) %>%
    left_join(
      within_group_umbrella %>% filter(level == level_key) %>% select(group, q_value),
      by = "group"
    )
  label_lines <- c(
    "Within-group time PERMANOVA",
    paste0(within_df$group, ": ", vapply(within_df$q_value, fmt_q_long, character(1)))
  )
  label_text <- paste(label_lines, collapse = "\n")

  x_min <- min(df$PCoA1, na.rm = TRUE)
  x_max <- max(df$PCoA1, na.rm = TRUE)
  y_min <- min(df$PCoA2, na.rm = TRUE)
  y_max <- max(df$PCoA2, na.rm = TRUE)
  x_range <- ifelse(is.finite(x_max - x_min), x_max - x_min, 1)
  y_range <- ifelse(is.finite(y_max - y_min), y_max - y_min, 1)

  label_x <- x_min + 0.03 * x_range
  label_y <- y_max - 0.03 * y_range

  cent_arrows <- cent %>%
    select(group, time, PCoA1, PCoA2) %>%
    pivot_wider(names_from = time, values_from = c(PCoA1, PCoA2)) %>%
    filter(!is.na(PCoA1_baseline) & !is.na(PCoA1_week2))

  ggplot(df, aes(x = PCoA1, y = PCoA2)) +
    geom_line(
      data = paired_scores,
      aes(group = subject_id, color = group),
      alpha = 0.20,
      linewidth = 0.4,
      show.legend = FALSE
    ) +
    geom_point(aes(color = group, shape = time), size = 2.3, alpha = 0.9) +
    geom_segment(
      data = cent_arrows,
      aes(
        x = PCoA1_baseline,
        y = PCoA2_baseline,
        xend = PCoA1_week2,
        yend = PCoA2_week2,
        color = group
      ),
      arrow = arrow(length = unit(0.15, "cm")),
      linewidth = 0.85
    ) +
    geom_point(data = cent, aes(color = group, shape = time), size = 4.3) +
    geom_label(
      aes(x = label_x, y = label_y),
      label = label_text,
      hjust = 0,
      vjust = 1,
      size = 3.0,
      fill = "white",
      alpha = 0.8,
      inherit.aes = FALSE
    ) +
    scale_color_manual(values = group_colors) +
    scale_shape_manual(values = time_shapes) +
    coord_equal() +
    labs(title = panel_title, x = xlab, y = ylab) +
    theme_classic() +
    theme(plot.title = element_text(face = "bold"))
}

scores_umbrella$level <- factor(scores_umbrella$level, levels = c("species", "genus", "phylum"))

p_pcoa_species <- plot_pcoa_panel("species", "A  Species")
p_pcoa_genus <- plot_pcoa_panel("genus", "B  Genus")
p_pcoa_phylum <- plot_pcoa_panel("phylum", "C  Phylum")

fig2 <- p_pcoa_species + p_pcoa_genus + p_pcoa_phylum +
  plot_layout(nrow = 1, guides = "collect") &
  theme(legend.position = "right")

fig2 <- fig2 + plot_annotation(
  title = "Aitchison PCoA trajectories (paired baseline -> week2)",
  subtitle = "Points are samples; faint lines connect paired baseline\u2192week2 samples; large points/arrows show group centroids",
  theme = theme(plot.title = element_text(face = "bold"))
)

save_plot_logged(
  fig2,
  file.path("results", "figures", "FigS_beta_pcoa_trajectories_umbrella_species_genus_phylum.png"),
  width = 12,
  height = 4.5
)
save_plot_logged(
  fig2,
  file.path("results", "figures", "FigS_beta_pcoa_trajectories_umbrella_species_genus_phylum.pdf"),
  width = 12,
  height = 4.5
)

# -----------------------------
# Optional Umbrella Figure 3: PCoA by timepoint (DESCRIPTIVE)
# -----------------------------
fmt_p_simple <- function(p) {
  if (is.na(p)) return("p=NA")
  if (p < 0.001) return("p<0.001")
  paste0("p=", signif(p, 3))
}

by_time_perm <- bind_rows(lapply(results, `[[`, "by_time_perm"))
by_time_disp <- bind_rows(lapply(results, `[[`, "by_time_disp"))

if (nrow(scores_umbrella) > 0 && nrow(by_time_perm) > 0) {
  by_time_labels <- by_time_perm %>%
    select(level, time, permanova_p = p_value) %>%
    left_join(
      by_time_disp %>% select(level, time, dispersion_p = p_value),
      by = c("level", "time")
    ) %>%
    mutate(
      label_text = paste0(
        "PERMANOVA ", vapply(permanova_p, fmt_p_simple, character(1)), "\n",
        "Dispersion ", vapply(dispersion_p, fmt_p_simple, character(1))
      )
    )

  label_pos <- scores_umbrella %>%
    group_by(level, time) %>%
    summarise(
      x_min = min(PCoA1, na.rm = TRUE),
      x_max = max(PCoA1, na.rm = TRUE),
      y_min = min(PCoA2, na.rm = TRUE),
      y_max = max(PCoA2, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      x_range = ifelse(is.finite(x_max - x_min), x_max - x_min, 1),
      y_range = ifelse(is.finite(y_max - y_min), y_max - y_min, 1),
      label_x = x_min + 0.03 * x_range,
      label_y = y_max - 0.03 * y_range
    )

  label_df <- label_pos %>%
    left_join(by_time_labels, by = c("level", "time"))

  p_bytime <- ggplot(scores_umbrella, aes(x = PCoA1, y = PCoA2)) +
    geom_point(aes(color = group), size = 2.2, alpha = 0.9) +
    stat_ellipse(aes(color = group), type = "t", level = 0.95, linewidth = 0.6) +
    geom_label(
      data = label_df,
      aes(x = label_x, y = label_y, label = label_text),
      hjust = 0,
      vjust = 1,
      size = 3.0,
      fill = "white",
      alpha = 0.8,
      inherit.aes = FALSE
    ) +
    scale_color_manual(values = group_colors) +
    facet_grid(time ~ level) +
    coord_equal() +
    labs(
      title = "Aitchison PCoA by timepoint",
      subtitle = "Ellipses are 95% t ellipses; labels show PERMANOVA and dispersion p-values",
      x = "PCoA1",
      y = "PCoA2"
    ) +
    theme_classic() +
    theme(
      plot.title = element_text(face = "bold"),
      strip.text = element_text(face = "bold")
    )

  save_plot_logged(
    p_bytime,
    file.path("results", "figures", "FigS_beta_pcoa_by_time_umbrella_species_genus_phylum.png"),
    width = 12,
    height = 7
  )
  save_plot_logged(
    p_bytime,
    file.path("results", "figures", "FigS_beta_pcoa_by_time_umbrella_species_genus_phylum.pdf"),
    width = 12,
    height = 7
  )
}

log_msg("Run completed: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))