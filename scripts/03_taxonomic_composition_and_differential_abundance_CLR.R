#!/usr/bin/env Rscript

# EOsPerio microbiome analysis pipeline
# Paired 3-arm trial: H2O, CSEO, CHX; baseline vs week2

# ----------------------------
# User-editable settings
# ----------------------------
metadata_file <- "data/metadata.csv"
abundance_files <- list(
  phylum  = "data/phylum_abundance.csv",
  genus   = "data/genus_abundance.csv",
  species = "data/species_abundance.csv"
)

results_root <- "results"
figure_dir <- file.path(results_root, "figures")
table_dir <- file.path(results_root, "tables")
log_dir <- file.path(results_root, "logs")

# Top taxa shown in composition figures (rest collapsed into Others)
top_taxa_counts <- c(phylum = 8, genus = 12, species = 15)

# DA figure display caps
primary_display_caps <- c(phylum = 10, genus = 10, species = 20)
within_display_caps  <- c(phylum = 10, genus = 10, species = 10)

# Keep phylum ratio analysis retired from the active default pipeline.
run_phylum_ratio <- FALSE

# DA filtering thresholds (applied only to DA testing)
filter_rules <- list(
  phylum  = list(prevalence = 0.10, mean_abundance = 0.001),   # 0.1%
  genus   = list(prevalence = 0.15, mean_abundance = 0.0005),  # 0.05%
  species = list(prevalence = 0.20, mean_abundance = 0.0001)   # 0.01%
)

# Relative-abundance detection
rel_sum_tol_1 <- 0.02     # tolerance around 1
rel_sum_tol_100 <- 2      # tolerance around 100
rel_sum_majority <- 0.80  # fraction of samples required

# Pseudocount fallback
pseudocount_fallback <- 1e-6

# If TRUE, automatically install missing packages
auto_install <- FALSE

# Include exploratory CHX vs CSEO differential-change contrast
include_exploratory_contrast <- TRUE

# Show x-axis sample labels in per-sample panel
show_sample_labels <- c(phylum = FALSE, genus = FALSE, species = FALSE)

# Figure sizes
composition_fig_size <- c(width = 11, height = 6)
primary_da_fig_size  <- c(width = 11, height = 6)
within_da_fig_size   <- c(width = 11, height = 7)
ratio_fig_size       <- c(width = 7, height = 5)
combined_da_fig_size <- c(width = 8.6, height = NA_real_)

# ----------------------------
# Packages
# ----------------------------
required_pkgs <- c(
  "dplyr", "tidyr", "ggplot2", "readr", "stringr", "purrr",
  "lme4", "lmerTest", "emmeans", "patchwork", "forcats"
)

install_if_missing <- function(pkgs, auto_install = FALSE) {
  missing <- pkgs[!pkgs %in% rownames(installed.packages())]
  if (length(missing) > 0) {
    if (!auto_install) {
      stop("Missing packages: ", paste(missing, collapse = ", "),
           ". Set auto_install <- TRUE to install them.")
    }
    install.packages(missing, repos = "https://cloud.r-project.org")
  }
}

install_if_missing(required_pkgs, auto_install)

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
  library(stringr)
  library(purrr)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(patchwork)
  library(forcats)
})

# ----------------------------
# Helpers
# ----------------------------
calc_clr <- function(x, pseudocount = 1e-5) {
  x_pseudo <- x + pseudocount
  log_x <- log10(x_pseudo)
  return(log_x - mean(log_x))
}

for (dir_path in c(results_root, figure_dir, table_dir, log_dir)) {
  if (!dir.exists(dir_path)) dir.create(dir_path, recursive = TRUE)
}
qc_file <- file.path(log_dir, "taxonomic_analysis_QC.txt")
qc_lines <- c(
  paste0("EOsPerio microbiome QC log - ", Sys.time()),
  ""
)
qc_add <- function(...) {
  line <- paste0(...)
  qc_lines <<- c(qc_lines, line)
  message(line)
}
qc_flush <- function() {
  writeLines(qc_lines, qc_file)
}
on.exit(qc_flush(), add = TRUE)

auto_color_palette <- function(n) {
  base <- c("#0072B2", "#E69F00", "#009E73", "#D55E00",
            "#CC79A7", "#F0E442", "#56B4E9", "#000000")
  grDevices::colorRampPalette(base)(n)
}

has_working_cairo <- function() {
  !is.null(tryCatch(suppressWarnings(grDevices::cairoVersion()), error = function(e) NULL))
}

choose_da_font_family <- function() {
  if (has_working_cairo() && requireNamespace("systemfonts", quietly = TRUE)) {
    font_families <- unique(tolower(systemfonts::system_fonts()$family))
    if ("arial" %in% font_families) {
      return("Arial")
    }
  }
  "sans"
}

pt_to_geom_text <- function(pt) {
  pt / 2.845276
}

panel_height_from_taxa <- function(n_taxa, row_height, extra_height, min_height) {
  max(min_height, extra_height + (n_taxa * row_height))
}

save_pdf_plot <- function(filename, plot, width, height) {
  if (has_working_cairo()) {
    ggsave(filename = filename, plot = plot, width = width, height = height,
           units = "in", device = cairo_pdf)
  } else {
    ggsave(filename = filename, plot = plot, width = width, height = height,
           units = "in")
  }
}

save_png_plot <- function(filename, plot, width, height, dpi = 300) {
  if (has_working_cairo()) {
    ggsave(filename = filename, plot = plot, width = width, height = height,
           units = "in", dpi = dpi, type = "cairo")
  } else {
    ggsave(filename = filename, plot = plot, width = width, height = height,
           units = "in", dpi = dpi)
  }
}

set_plot_panel_height <- function(plot_obj, panel_height_mm) {
  plot_grob <- ggplotGrob(plot_obj)
  panel_rows <- unique(plot_grob$layout$t[grepl("^panel", plot_grob$layout$name)])

  if (length(panel_rows) == 0) {
    stop("Could not find panel row in plot grob.")
  }

  row_height_each <- grid::unit(panel_height_mm / length(panel_rows), "mm")
  plot_grob$heights[panel_rows] <- rep(row_height_each, length(panel_rows))
  plot_grob
}

grob_total_height_mm <- function(plot_grob) {
  grid::convertHeight(sum(plot_grob$heights), "mm", valueOnly = TRUE)
}

strip_trailing_char <- function(x) {
  sub("[^A-Za-z0-9]$", "", x)
}

strip_trailing_one <- function(x) {
  sub("1$", "", x)
}

harmonize_sample_ids <- function(abn_ids_raw, meta_ids_trim, context_label = "") {
  abn_trim <- trimws(abn_ids_raw)

  if (anyDuplicated(abn_trim)) {
    dup_ids <- unique(abn_trim[duplicated(abn_trim)])
    stop("Duplicate sample IDs after trimming in ", context_label, ": ",
         paste(dup_ids, collapse = ", "))
  }

  match_idx <- match(abn_trim, meta_ids_trim)

  # Attempt one-off trailing-character fixes for unmatched IDs
  unmatched_idx <- which(is.na(match_idx))
  corrections <- data.frame(
    original = character(),
    corrected = character(),
    reason = character(),
    stringsAsFactors = FALSE
  )

  if (length(unmatched_idx) > 0) {
    candidate <- strip_trailing_char(abn_trim[unmatched_idx])
    can_fix <- candidate != abn_trim[unmatched_idx] & candidate %in% meta_ids_trim

    # enforce one-to-one mapping and no collisions with already matched IDs
    already_matched <- meta_ids_trim[match_idx[!is.na(match_idx)]]
    duplicate_candidate <- candidate[duplicated(candidate)]

    ok <- can_fix & !(candidate %in% duplicate_candidate) & !(candidate %in% already_matched)

    if (any(ok)) {
      fixes <- data.frame(
        original = abn_trim[unmatched_idx][ok],
        corrected = candidate[ok],
        reason = "trim_trailing_char",
        stringsAsFactors = FALSE
      )
      corrections <- bind_rows(corrections, fixes)
      abn_trim[unmatched_idx][ok] <- candidate[ok]
    }
  }

  match_idx <- match(abn_trim, meta_ids_trim)

  # Attempt trailing '1' fix for remaining unmatched IDs (both sides)
  unmatched_idx <- which(is.na(match_idx))
  if (length(unmatched_idx) > 0) {
    abn_unmatched <- abn_trim[unmatched_idx]
    abn_canon <- strip_trailing_one(abn_unmatched)
    meta_canon <- strip_trailing_one(meta_ids_trim)

    already_matched <- meta_ids_trim[match_idx[!is.na(match_idx)]]

    candidate_meta <- lapply(seq_along(abn_unmatched), function(i) {
      which(meta_canon == abn_canon[i] & !(meta_ids_trim %in% already_matched))
    })

    cand_idx <- sapply(candidate_meta, function(idx) if (length(idx) == 1) idx else NA_integer_)
    dup_meta <- cand_idx[!is.na(cand_idx) & duplicated(cand_idx)]

    ok <- !is.na(cand_idx) & !(cand_idx %in% dup_meta)
    ok <- ok & (str_detect(abn_unmatched, "1$") | str_detect(meta_ids_trim[cand_idx], "1$"))

    if (any(ok)) {
      fixes <- data.frame(
        original = abn_unmatched[ok],
        corrected = meta_ids_trim[cand_idx[ok]],
        reason = "ignore_trailing_1",
        stringsAsFactors = FALSE
      )
      corrections <- bind_rows(corrections, fixes)
      abn_trim[unmatched_idx][ok] <- meta_ids_trim[cand_idx[ok]]
    }
  }

  match_idx <- match(abn_trim, meta_ids_trim)

  if (nrow(corrections) > 0) {
    qc_add("Sample ID corrections applied (", context_label, "):")
    apply(corrections, 1, function(r) {
      qc_add("  ", r[["original"]], " -> ", r[["corrected"]], " (", r[["reason"]], ")")
    })
  }

  # Mismatch report
  if (any(is.na(match_idx))) {
    unmatched_abn <- abn_trim[is.na(match_idx)]
    unmatched_meta <- setdiff(meta_ids_trim, abn_trim)
    qc_add("Sample ID mismatch in ", context_label, ":")
    qc_add("  Unmatched abundance IDs: ", paste(unmatched_abn, collapse = ", "))
    qc_add("  Unmatched metadata IDs: ", paste(unmatched_meta, collapse = ", "))
    qc_flush()
    stop("Sample ID mismatch detected in ", context_label, ". See QC log for details.")
  }

  keep_idx <- which(!is.na(match_idx))
  mapped_meta <- meta_ids_trim[match_idx[keep_idx]]
  dropped_abn <- setdiff(abn_trim, mapped_meta)
  dropped_meta <- setdiff(meta_ids_trim, mapped_meta)

  list(
    keep_idx = keep_idx,
    mapped_meta = mapped_meta,
    dropped_abn = dropped_abn,
    dropped_meta = dropped_meta
  )
}

check_pairs <- function(meta_df, context_label = "") {
  # One sample per subject per timepoint
  duplicates <- meta_df %>% count(SubjectID, Time) %>% filter(n > 1)
  if (nrow(duplicates) > 0) {
    qc_add("Duplicate SubjectID-Time entries in ", context_label)
    qc_flush()
    stop("Duplicate SubjectID-Time entries detected. See QC log.")
  }

  # Group must be constant within subject
  group_check <- meta_df %>% group_by(SubjectID) %>% summarise(n_groups = n_distinct(Group))
  if (any(group_check$n_groups > 1)) {
    bad_subjects <- group_check %>% filter(n_groups > 1) %>% pull(SubjectID)
    qc_add("Group mismatch within subject (", context_label, "): ", paste(bad_subjects, collapse = ", "))
    qc_flush()
    stop("Group is not constant within subject. See QC log.")
  }

  # Keep only complete pairs
  pair_status <- meta_df %>%
    group_by(SubjectID) %>%
    summarise(has_baseline = any(Time == "baseline"),
              has_week2 = any(Time == "week2"))

  paired_subjects <- pair_status %>% filter(has_baseline & has_week2) %>% pull(SubjectID)
  meta_df %>% filter(SubjectID %in% paired_subjects)
}

detect_relative_abundance <- function(mat) {
  sums <- colSums(mat, na.rm = TRUE)

  rel1 <- mean(abs(sums - 1) <= rel_sum_tol_1)
  rel100 <- mean(abs(sums - 100) <= rel_sum_tol_100)

  if (rel1 >= rel_sum_majority) {
    list(type = "relative", mat = mat)
  } else if (rel100 >= rel_sum_majority) {
    list(type = "percent", mat = mat / 100)
  } else {
    # TSS normalization
    zero_sums <- sums == 0
    if (any(zero_sums)) {
      sums[zero_sums] <- NA
    }
    list(type = "tss", mat = sweep(mat, 2, sums, "/"))
  }
}

get_pseudocount <- function(rel_mat) {
  min_pos <- min(rel_mat[rel_mat > 0], na.rm = TRUE)
  if (!is.finite(min_pos)) return(pseudocount_fallback)
  pc <- min_pos / 2
  if (!is.finite(pc) || pc <= 0) return(pseudocount_fallback)
  pc
}

build_contrast_vectors <- function(emm_df) {
  idx <- function(group, time) {
    which(emm_df$Group == group & emm_df$Time == time)
  }
  n <- nrow(emm_df)
  vec <- function(w2_grp, bl_grp, ctrl_w2, ctrl_bl) {
    v <- rep(0, n)
    v[idx(w2_grp, "week2")] <-  1
    v[idx(bl_grp, "baseline")] <- -1
    v[idx(ctrl_w2, "week2")] <- -1
    v[idx(ctrl_bl, "baseline")] <-  1
    v
  }

  list(
    primary_CSEO_vs_H2O = vec("CSEO", "CSEO", "H2O", "H2O"),
    primary_CHX_vs_H2O  = vec("CHX", "CHX", "H2O", "H2O"),
    within_H2O          = {
      v <- rep(0, n)
      v[idx("H2O", "week2")] <- 1
      v[idx("H2O", "baseline")] <- -1
      v
    },
    within_CSEO = {
      v <- rep(0, n)
      v[idx("CSEO", "week2")] <- 1
      v[idx("CSEO", "baseline")] <- -1
      v
    },
    within_CHX = {
      v <- rep(0, n)
      v[idx("CHX", "week2")] <- 1
      v[idx("CHX", "baseline")] <- -1
      v
    },
    exploratory_CHX_vs_CSEO = vec("CHX", "CHX", "CSEO", "CSEO")
  )
}

fit_taxon_models <- function(long_df, rank_label, pseudocount, filter_rule) {
  # Filter taxa for DA
  taxa_stats <- long_df %>%
    group_by(Taxon) %>%
    summarise(
      prevalence = mean(RelativeAbundance > 0, na.rm = TRUE),
      mean_abundance = mean(RelativeAbundance, na.rm = TRUE),
      n_samples = n(),
      .groups = "drop"
    )

  filtered_taxa <- taxa_stats %>%
    mutate(keep = prevalence >= filter_rule$prevalence & mean_abundance >= filter_rule$mean_abundance)

  taxa_keep <- filtered_taxa %>% filter(keep) %>% pull(Taxon)

  qc_add(rank_label, " taxa before filtering: ", nrow(taxa_stats))
  qc_add(rank_label, " taxa after filtering: ", length(taxa_keep))

  if (length(taxa_keep) == 0) {
    qc_add("No taxa passed filtering for ", rank_label)
    return(list(
      filtered_taxa = filtered_taxa,
      results = NULL,
      pseudocount = pseudocount
    ))
  }

  # Fit per-taxon models
  results <- map_dfr(taxa_keep, function(taxon) {
    df_taxon <- long_df %>% filter(Taxon == taxon)

    # Skip if no variance
    if (length(unique(df_taxon$RelativeAbundance)) < 2) {
      return(NULL)
    }

    df_taxon <- df_taxon %>% mutate(y = CLR_Abundance)

    model <- tryCatch(
      lmer(y ~ Group * Time + (1 | SubjectID), data = df_taxon, REML = FALSE,
           control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5))),
      error = function(e) NULL
    )

    if (is.null(model)) return(NULL)

    emm <- tryCatch(emmeans(model, ~ Group * Time), error = function(e) NULL)
    if (is.null(emm)) return(NULL)

    emm_df <- as.data.frame(emm)
    contrast_list <- build_contrast_vectors(emm_df)

    if (!include_exploratory_contrast) {
      contrast_list$exploratory_CHX_vs_CSEO <- NULL
    }

    cont <- contrast(emm, contrast_list)
    cont_sum <- summary(cont, infer = TRUE)

    cont_sum %>%
      mutate(
        Taxon = taxon,
        Rank = rank_label,
        contrast = contrast,
        estimate_clr = estimate,
        se_clr = SE,
        df = df,
        t_value = t.ratio,
        p_value = p.value,
        ci_low_clr = lower.CL,
        ci_high_clr = upper.CL,
        clr_log2_effect = estimate_clr * log2(10),
        se_clr_log2 = se_clr * log2(10),
        ci_low_clr_log2 = ci_low_clr * log2(10),
        ci_high_clr_log2 = ci_high_clr * log2(10)
      ) %>%
      select(Taxon, Rank, contrast, estimate_clr, se_clr, df, t_value, p_value,
             ci_low_clr, ci_high_clr, clr_log2_effect, se_clr_log2,
             ci_low_clr_log2, ci_high_clr_log2)
  })

  list(
    filtered_taxa = filtered_taxa,
    results = results,
    pseudocount = pseudocount
  )
}

adjust_fdr <- function(results_df, family) {
  if (is.null(results_df) || nrow(results_df) == 0) return(results_df)
  results_df %>% mutate(q_value = p.adjust(p_value, method = "BH"))
}

select_display_taxa <- function(df, max_n) {
  df <- df %>% mutate(q_value = ifelse(is.na(q_value), 1, q_value))
  df_q05 <- df %>% filter(q_value < 0.05)
  df_q10 <- df %>% filter(q_value < 0.10 & q_value >= 0.05)
  sig_levels <- c("q<0.05", "0.05<=q<0.10")

  n_q05 <- nrow(df_q05)
  n_q10 <- nrow(df_q10)
  n_total <- n_q05 + n_q10

  note <- NULL
  truncated <- FALSE

  if (n_total == 0) {
    return(list(
      data = df[0, ],
      note = "No taxa with q < 0.10",
      truncated = FALSE,
      n_q05 = n_q05,
      n_total = n_total
    ))
  }

  if (n_q05 >= max_n) {
    df_sel <- df_q05 %>%
      arrange(q_value, desc(abs(clr_log2_effect))) %>%
      slice_head(n = max_n)
    truncated <- n_q05 > max_n
    if (truncated) {
      note <- paste0("Showing top ", max_n, " of ", n_q05,
                     " taxa with q < 0.05; full results in supplementary table")
    }
  } else {
    n_remaining <- max_n - n_q05
    df_add <- df_q10 %>%
      arrange(q_value, desc(abs(clr_log2_effect))) %>%
      slice_head(n = n_remaining)
    df_sel <- bind_rows(df_q05, df_add)
    truncated <- n_total > max_n
    if (truncated) {
      note <- paste0("Showing top ", max_n, " of ", n_total,
                     " taxa with q < 0.10; full results in supplementary table")
    }
  }

  df_sel <- df_sel %>%
    mutate(
      sig_tier = factor(case_when(
        q_value < 0.05 ~ "q<0.05",
        q_value < 0.10 ~ "0.05<=q<0.10",
        TRUE ~ NA_character_
      ), levels = sig_levels)
    )

  list(
    data = df_sel,
    note = note,
    truncated = truncated,
    n_q05 = n_q05,
    n_total = n_total
  )
}

prepare_primary_plot_data <- function(results_df, contrast_name, max_n) {
  df <- results_df %>% filter(contrast == contrast_name)
  sel <- select_display_taxa(df, max_n)

  plot_df <- sel$data
  if (nrow(plot_df) > 0) {
    plot_df <- plot_df %>%
      arrange(clr_log2_effect) %>%
      mutate(Taxon = factor(Taxon, levels = unique(Taxon)))
  }

  list(
    data = plot_df,
    note = sel$note,
    truncated = sel$truncated,
    n_total = sel$n_total,
    n_q05 = sel$n_q05
  )
}

plot_da_panel <- function(df, title, note, add_q_labels = FALSE,
                          base_family = "sans", base_size = 11,
                          title_size = base_size, subtitle_size = 9,
                          q_label_size_pt = 7,
                          show_legend = TRUE,
                          compact_rows = FALSE,
                          include_subtitle = TRUE,
                          y_expand_mult = NULL,
                          y_expand_add = NULL,
                          x_label = "CLR effect (log2 ratio units; difference-in-differences)") {
  subtitle_text <- if (include_subtitle) note else NULL
  top_margin <- if (compact_rows) 2 else 5.5
  bottom_margin <- if (compact_rows) 2 else 5.5
  right_margin <- if (add_q_labels) 40 else 8
  if (is.null(y_expand_mult)) {
    y_expand_mult <- if (compact_rows) c(0.01, 0.01) else c(0.05, 0.05)
  }
  if (is.null(y_expand_add)) {
    y_expand_add <- if (compact_rows) c(0.05, 0.05) else c(0.15, 0.15)
  }

  if (nrow(df) == 0) {
    return(
      ggplot() +
        annotate("text", x = 0, y = 0, label = note, size = 3.8, color = "grey30") +
        labs(title = title, x = NULL, y = NULL) +
        theme_void(base_size = base_size, base_family = base_family) +
        theme(
          plot.title = element_text(face = "bold", hjust = 0.5, size = title_size, family = base_family),
          plot.margin = margin(top_margin, right_margin, bottom_margin, 5.5)
        )
    )
  }

  df <- df %>% mutate(q_label = sprintf("q=%.3f", q_value))
  x_max <- max(df$ci_high_clr_log2, df$clr_log2_effect, na.rm = TRUE)
  x_min <- min(df$ci_low_clr_log2, df$clr_log2_effect, na.rm = TRUE)
  x_span <- max(0.5, x_max - x_min)
  x_pad <- max(0.15, 0.08 * x_span)
  label_x <- x_max + x_pad

  p <- ggplot(df, aes(x = clr_log2_effect, y = Taxon)) +
    geom_vline(xintercept = 0, color = "grey60", linewidth = 0.4) +
    geom_errorbarh(aes(xmin = ci_low_clr_log2, xmax = ci_high_clr_log2), height = 0.2, color = "grey50") +
    geom_point(aes(shape = sig_tier), size = 2.6, fill = "black") +
    scale_shape_manual(
      name = "BH-FDR",
      values = c("q<0.05" = 16, "0.05<=q<0.10" = 1),
      breaks = c("q<0.05", "0.05<=q<0.10")
    ) +
    scale_y_discrete(expand = expansion(mult = y_expand_mult, add = y_expand_add)) +
    labs(title = title, subtitle = subtitle_text, x = x_label, y = NULL) +
    coord_cartesian(clip = "off") +
    theme_minimal(base_size = base_size, base_family = base_family) +
    theme(
      legend.position = if (show_legend) "bottom" else "none",
      plot.title = element_text(face = "bold", size = title_size, family = base_family),
      plot.subtitle = element_text(size = subtitle_size, family = base_family),
      axis.title = element_text(size = base_size, family = base_family),
      axis.text = element_text(size = base_size, family = base_family),
      legend.title = element_text(size = base_size, family = base_family),
      legend.text = element_text(size = base_size, family = base_family),
      plot.margin = margin(top_margin, right_margin, bottom_margin, 5.5)
    )

  if (add_q_labels) {
    p <- p +
      geom_text(aes(x = label_x, label = q_label), size = pt_to_geom_text(q_label_size_pt),
                hjust = 0, family = base_family) +
      expand_limits(x = label_x + x_pad)
  }

  p
}

plot_within_panel <- function(df, title, note, add_q_labels = FALSE) {
  if (nrow(df) == 0) {
    return(
      ggplot() +
        labs(title = title, subtitle = note, x = NULL, y = NULL) +
        theme_void(base_size = 11) +
        theme(
          plot.title = element_text(face = "bold", hjust = 0.5),
          plot.subtitle = element_text(size = 9, hjust = 0.5)
        )
    )
  }

  df <- df %>% mutate(q_label = sprintf("q=%.3f", q_value))
  x_max <- max(df$ci_high_clr_log2, df$clr_log2_effect, na.rm = TRUE)
  x_min <- min(df$ci_low_clr_log2, df$clr_log2_effect, na.rm = TRUE)
  x_pad <- max(0.1, 0.05 * (x_max - x_min))
  label_x <- x_max + x_pad

  p <- ggplot(df, aes(x = clr_log2_effect, y = Taxon)) +
    geom_vline(xintercept = 0, color = "grey60", linewidth = 0.4) +
    geom_errorbarh(aes(xmin = ci_low_clr_log2, xmax = ci_high_clr_log2), height = 0.2, color = "grey50") +
    geom_point(aes(shape = sig_tier), size = 2.4, fill = "black") +
    scale_shape_manual(
      name = "BH-FDR",
      values = c("q<0.05" = 16, "0.05<=q<0.10" = 1),
      breaks = c("q<0.05", "0.05<=q<0.10"),
      limits = c("q<0.05", "0.05<=q<0.10"),
      drop = FALSE
    ) +
    labs(title = title, subtitle = note, x = "CLR effect (log2 ratio units; within-arm change)", y = NULL) +
    theme_minimal(base_size = 11) +
    theme(
      legend.position = "bottom",
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(size = 9)
    )

  if (add_q_labels) {
    p <- p +
      geom_text(aes(x = label_x, label = q_label), size = 2.5, hjust = 0) +
      expand_limits(x = label_x + x_pad)
  }

  p
}

make_composition_plot <- function(long_df, rank_label, top_taxa, show_labels) {
  taxa_levels <- top_taxa$Taxon
  taxa_colors <- auto_color_palette(length(taxa_levels))
  names(taxa_colors) <- taxa_levels
  taxa_colors <- c(taxa_colors, Others = "#BDBDBD")

  comp_df <- long_df %>%
    mutate(Taxon = ifelse(Taxon %in% taxa_levels, Taxon, "Others")) %>%
    group_by(SampleID, Group, Time, Taxon) %>%
    summarise(RelativeAbundance = sum(RelativeAbundance, na.rm = TRUE), .groups = "drop") %>%
    mutate(Taxon = factor(Taxon, levels = c(taxa_levels, "Others")))

  # Panel A: mean stacked bars by group/time
  mean_df <- comp_df %>%
    group_by(Group, Time, Taxon) %>%
    summarise(mean_ra = mean(RelativeAbundance, na.rm = TRUE), .groups = "drop") %>%
    mutate(GroupTime = factor(
      paste(Group, Time, sep = " "),
      levels = c("H2O baseline", "H2O week2", "CSEO baseline", "CSEO week2", "CHX baseline", "CHX week2")
    ))

  panel_a <- ggplot(mean_df, aes(x = GroupTime, y = mean_ra, fill = Taxon)) +
    geom_col(width = 0.7) +
    scale_fill_manual(values = taxa_colors, drop = FALSE) +
    labs(
      title = paste0("EOsPerio ", str_to_title(rank_label), " composition"),
      subtitle = "Mean relative abundance by group/time (top taxa + Others)",
      x = NULL,
      y = "Mean sample relative abundance"
    ) +
    theme_minimal(base_size = 11) +
    theme(
      axis.text.x = element_text(angle = 30, hjust = 1),
      legend.position = "right",
      plot.title = element_text(face = "bold")
    )

  # Panel B: per-sample stacked bars
  subject_order <- long_df %>%
    distinct(SubjectID, Group) %>%
    arrange(Group, SubjectID) %>%
    group_by(Group) %>%
    mutate(SubjectOrder = row_number())

  sample_order <- long_df %>%
    distinct(SampleID, SubjectID, Group, Time) %>%
    left_join(subject_order, by = c("SubjectID", "Group")) %>%
    select(SampleID, Group, Time, SubjectOrder)

  comp_sample_df <- comp_df %>%
    left_join(sample_order, by = c("SampleID", "Group", "Time"))

  panel_b <- ggplot(comp_sample_df, aes(x = SubjectOrder, y = RelativeAbundance, fill = Taxon)) +
    geom_col(width = 0.9) +
    facet_grid(Time ~ Group, scales = "free_x", space = "free_x") +
    scale_fill_manual(values = taxa_colors, drop = FALSE) +
    labs(
      title = "Per-sample composition (heterogeneity)",
      x = NULL,
      y = "Sample relative abundance"
    ) +
    theme_minimal(base_size = 9) +
    theme(
      axis.text.x = if (show_labels) element_text(angle = 90, vjust = 0.5, size = 5) else element_blank(),
      axis.ticks.x = if (show_labels) element_line() else element_blank(),
      legend.position = "none",
      plot.title = element_text(face = "bold")
    )

  panel_a + panel_b + plot_layout(widths = c(2.1, 1))
}

# ----------------------------
# Read metadata
# ----------------------------
meta_raw <- read_csv(metadata_file, show_col_types = FALSE)
required_cols <- c("#NAME", "SubjectID", "Group", "Time")
missing_cols <- setdiff(required_cols, names(meta_raw))
if (length(missing_cols) > 0) {
  stop("Metadata missing required columns: ", paste(missing_cols, collapse = ", "))
}

meta <- meta_raw %>%
  mutate(
    SampleID = trimws(.data[["#NAME"]]),
    SubjectID = as.character(SubjectID),
    Group = trimws(as.character(Group)),
    Time = trimws(as.character(Time))
  )

if (anyDuplicated(meta$SampleID)) {
  dup_ids <- unique(meta$SampleID[duplicated(meta$SampleID)])
  stop("Duplicate SampleID values in metadata after trimming: ", paste(dup_ids, collapse = ", "))
}

expected_groups <- c("H2O", "CSEO", "CHX")
expected_times <- c("baseline", "week2")
if (any(!meta$Group %in% expected_groups)) {
  bad <- unique(meta$Group[!meta$Group %in% expected_groups])
  stop("Unexpected Group values: ", paste(bad, collapse = ", "))
}
if (any(!meta$Time %in% expected_times)) {
  bad <- unique(meta$Time[!meta$Time %in% expected_times])
  stop("Unexpected Time values: ", paste(bad, collapse = ", "))
}

meta <- meta %>%
  mutate(
    Group = factor(Group, levels = expected_groups),
    Time = factor(Time, levels = expected_times)
  )

qc_add("Metadata rows: ", nrow(meta))
qc_add("")

# ----------------------------
# Process each rank
# ----------------------------
rank_results <- list()

for (rank_label in names(abundance_files)) {
  file_path <- abundance_files[[rank_label]]
  qc_add("--- Processing ", rank_label, " ---")
  qc_add("File: ", file_path)

  abn_raw <- read_csv(file_path, show_col_types = FALSE)
  taxon_col <- names(abn_raw)[1]

  abn_raw <- abn_raw %>% rename(Taxon = all_of(taxon_col))
  abn_raw$Taxon <- trimws(as.character(abn_raw$Taxon))

  sample_cols <- setdiff(names(abn_raw), "Taxon")
  abn_raw <- abn_raw %>% mutate(across(all_of(sample_cols), as.numeric))

  # Harmonize sample IDs
  harmon <- harmonize_sample_ids(sample_cols, meta$SampleID, context_label = rank_label)

  abn_raw <- abn_raw %>%
    select(Taxon, all_of(sample_cols[harmon$keep_idx]))

  new_names <- c("Taxon", harmon$mapped_meta)
  colnames(abn_raw) <- new_names

  if (length(harmon$dropped_abn) > 0) {
    qc_add("Dropped abundance samples (not in metadata): ", paste(harmon$dropped_abn, collapse = ", "))
  }
  if (length(harmon$dropped_meta) > 0) {
    qc_add("Dropped metadata samples (not in abundance): ", paste(harmon$dropped_meta, collapse = ", "))
  }

  # Collapse duplicate taxa
  dup_taxa <- abn_raw$Taxon[duplicated(abn_raw$Taxon)]
  if (length(dup_taxa) > 0) {
    qc_add("Duplicate taxa detected after trimming (", rank_label, "); collapsing by sum: ",
           paste(unique(dup_taxa), collapse = ", "))
    abn_raw <- abn_raw %>%
      group_by(Taxon) %>%
      summarise(across(where(is.numeric), sum), .groups = "drop")
  }

  # Align metadata to abundance
  meta_rank <- meta %>% filter(SampleID %in% harmon$mapped_meta)
  meta_rank <- check_pairs(meta_rank, context_label = rank_label)

  # Keep only complete paired subjects
  paired_ids <- unique(meta_rank$SubjectID)
  meta_rank <- meta_rank %>% filter(SubjectID %in% paired_ids)

  # Reorder abundance columns to match metadata sample order
  abn_raw <- abn_raw %>% select(Taxon, all_of(meta_rank$SampleID))

  qc_add("Retained paired subjects (", rank_label, "): ", length(unique(meta_rank$SubjectID)))
  qc_add("Subjects per group (", rank_label, "):")
  group_counts <- meta_rank %>%
    distinct(SubjectID, Group) %>%
    count(Group)
  for (i in seq_len(nrow(group_counts))) {
    qc_add("  ", group_counts$Group[i], ": ", group_counts$n[i])
  }

  # Convert abundance matrix to numeric
  abn_mat <- abn_raw %>%
    select(-Taxon) %>%
    mutate(across(everything(), as.numeric)) %>%
    as.matrix()

  rel_detect <- detect_relative_abundance(abn_mat)
  rel_mat <- rel_detect$mat
  qc_add("Normalization for ", rank_label, ": ", rel_detect$type)

  pseudocount <- get_pseudocount(rel_mat)
  qc_add("Pseudocount for ", rank_label, ": ", signif(pseudocount, 3))
  qc_add("DA outcome for ", rank_label, ": CLR-transformed relative abundance")

  # Build long tables
  abn_rel <- as_tibble(rel_mat)
  colnames(abn_rel) <- meta_rank$SampleID
  abn_rel <- bind_cols(Taxon = abn_raw$Taxon, abn_rel)

  long_raw <- abn_raw %>%
    pivot_longer(-Taxon, names_to = "SampleID", values_to = "Abundance")

  long_rel <- abn_rel %>%
    pivot_longer(-Taxon, names_to = "SampleID", values_to = "RelativeAbundance")

  long_df <- long_raw %>%
    left_join(long_rel, by = c("Taxon", "SampleID")) %>%
    left_join(meta_rank %>% select(SampleID, SubjectID, Group, Time), by = "SampleID") %>%
    mutate(
      Rank = rank_label,
      Group = factor(Group, levels = expected_groups),
      Time = factor(Time, levels = expected_times)
    ) %>%
    group_by(SampleID) %>%
    mutate(CLR_Abundance = calc_clr(RelativeAbundance, pseudocount = pseudocount)) %>%
    ungroup()

  # Top taxa for composition
  top_n <- top_taxa_counts[[rank_label]]
  top_taxa <- long_df %>%
    group_by(Taxon) %>%
    summarise(mean_ra = mean(RelativeAbundance, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(mean_ra)) %>%
    slice_head(n = top_n)

  qc_add("Top taxa (", rank_label, "): ", paste(top_taxa$Taxon, collapse = ", "))

  # Save top taxa table
  write_csv(top_taxa, file.path(table_dir, paste0(rank_label, "_top_taxa_for_composition.csv")))

  # Mean relative abundance by group/time
  mean_rel <- long_df %>%
    group_by(Taxon, Group, Time) %>%
    summarise(mean_relative_abundance = mean(RelativeAbundance, na.rm = TRUE), .groups = "drop")
  write_csv(mean_rel, file.path(table_dir, paste0(rank_label, "_mean_rel_abundance_by_group_time.csv")))

  # DA modeling
  filter_rule <- filter_rules[[rank_label]]
  model_out <- fit_taxon_models(long_df, rank_label, pseudocount, filter_rule)

  filtered_taxa <- model_out$filtered_taxa
  write_csv(filtered_taxa, file.path(table_dir, paste0(rank_label, "_filtered_taxa.csv")))

  results_all <- model_out$results
  primary_res_rank <- NULL
  primary_chx_plot_data <- NULL

  if (!is.null(results_all) && nrow(results_all) > 0) {
    primary_res <- results_all %>% filter(str_detect(contrast, "^primary_"))
    within_res  <- results_all %>% filter(str_detect(contrast, "^within_"))
    expl_res    <- results_all %>% filter(str_detect(contrast, "^exploratory_"))

    primary_res <- adjust_fdr(primary_res, "primary")
    within_res  <- adjust_fdr(within_res, "within")
    expl_res    <- adjust_fdr(expl_res, "exploratory")
    primary_res_rank <- primary_res

    write_csv(primary_res, file.path(table_dir, paste0(rank_label, "_primary_DA_results.csv")))
    write_csv(within_res, file.path(table_dir, paste0(rank_label, "_within_arm_results.csv")))
    if (nrow(expl_res) > 0) {
      write_csv(expl_res, file.path(table_dir, paste0(rank_label, "_exploratory_results.csv")))
    }

    # Primary DA figure
    primary_cap <- primary_display_caps[[rank_label]]
    add_q_labels <- rank_label %in% c("phylum", "genus")

    cseo_plot_data <- prepare_primary_plot_data(primary_res, "primary_CSEO_vs_H2O", primary_cap)
    chx_plot_data  <- prepare_primary_plot_data(primary_res, "primary_CHX_vs_H2O", primary_cap)
    primary_chx_plot_data <- chx_plot_data

    p1 <- plot_da_panel(cseo_plot_data$data, "CSEO change vs H2O change", cseo_plot_data$note, add_q_labels)
    p2 <- plot_da_panel(chx_plot_data$data,  "CHX change vs H2O change", chx_plot_data$note, add_q_labels)

    da_caption_primary <- paste(
      "Filled black circle = BH-FDR q < 0.05; open circle = 0.05 ≤ q < 0.10;",
      "horizontal line = 95% CI for CLR log-ratio effect (log2 units); vertical line at 0 = no differential change."
    )

    p_primary <- (p1 + p2 + plot_layout(ncol = 2, guides = "collect")) &
      theme(legend.position = "bottom")
    p_primary <- p_primary +
      plot_annotation(
        title = paste0(str_to_title(rank_label), " differential change vs H2O"),
        subtitle = "Positive = greater increase (or smaller decrease) than H2O; Negative = greater decrease (or smaller increase) than H2O",
        caption = da_caption_primary
      )

    ggsave(
      filename = file.path(figure_dir, paste0("DA_", rank_label, "_primary_interaction.pdf")),
      plot = p_primary, width = primary_da_fig_size["width"], height = primary_da_fig_size["height"], units = "in"
    )
    ggsave(
      filename = file.path(figure_dir, paste0("DA_", rank_label, "_primary_interaction.png")),
      plot = p_primary, width = primary_da_fig_size["width"], height = primary_da_fig_size["height"], units = "in", dpi = 300
    )

    # Within-arm DA figure (supplementary)
    within_cap <- within_display_caps[[rank_label]]
    within_plot_data <- list(
      H2O  = prepare_primary_plot_data(within_res, "within_H2O", within_cap),
      CSEO = prepare_primary_plot_data(within_res, "within_CSEO", within_cap),
      CHX  = prepare_primary_plot_data(within_res, "within_CHX", within_cap)
    )

    da_caption_within <- paste(
      "Filled black circle = BH-FDR q < 0.05; open circle = 0.05 ≤ q < 0.10;",
      "horizontal line = 95% CI for CLR log-ratio effect (log2 units); vertical line at 0 = no within-arm change."
    )

    add_q_labels_within <- rank_label %in% c("phylum", "genus", "species")

    pw1 <- plot_within_panel(within_plot_data$H2O$data,  "H2O baseline → week2",  within_plot_data$H2O$note, add_q_labels_within)
    pw2 <- plot_within_panel(within_plot_data$CSEO$data, "CSEO baseline → week2", within_plot_data$CSEO$note, add_q_labels_within)
    pw3 <- plot_within_panel(within_plot_data$CHX$data,  "CHX baseline → week2",  within_plot_data$CHX$note, add_q_labels_within)

    p_within <- (pw1 + pw2 + pw3 + plot_layout(ncol = 1, guides = "collect")) &
      theme(legend.position = "bottom")
    p_within <- p_within +
      plot_annotation(title = paste0(str_to_title(rank_label), " within-arm changes"), caption = da_caption_within)

    ggsave(
      filename = file.path(figure_dir, paste0("DA_", rank_label, "_within_arm_supp.pdf")),
      plot = p_within, width = within_da_fig_size["width"], height = within_da_fig_size["height"], units = "in"
    )
    ggsave(
      filename = file.path(figure_dir, paste0("DA_", rank_label, "_within_arm_supp.png")),
      plot = p_within, width = within_da_fig_size["width"], height = within_da_fig_size["height"], units = "in", dpi = 300
    )

    if (rank_label == "species") {
      p_h2o <- (pw1 + plot_layout(guides = "collect")) & theme(legend.position = "bottom")
      p_h2o <- p_h2o + plot_annotation(title = "Species within-arm change: H2O", caption = da_caption_within)
      p_cseo <- (pw2 + plot_layout(guides = "collect")) & theme(legend.position = "bottom")
      p_cseo <- p_cseo + plot_annotation(title = "Species within-arm change: CSEO", caption = da_caption_within)
      p_chx <- (pw3 + plot_layout(guides = "collect")) & theme(legend.position = "bottom")
      p_chx <- p_chx + plot_annotation(title = "Species within-arm change: CHX", caption = da_caption_within)

      ggsave(
        filename = file.path(figure_dir, "DA_species_within_H2O_supp.pdf"),
        plot = p_h2o, width = within_da_fig_size["width"], height = within_da_fig_size["height"], units = "in"
      )
      ggsave(
        filename = file.path(figure_dir, "DA_species_within_H2O_supp.png"),
        plot = p_h2o, width = within_da_fig_size["width"], height = within_da_fig_size["height"], units = "in", dpi = 300
      )
      ggsave(
        filename = file.path(figure_dir, "DA_species_within_CSEO_supp.pdf"),
        plot = p_cseo, width = within_da_fig_size["width"], height = within_da_fig_size["height"], units = "in"
      )
      ggsave(
        filename = file.path(figure_dir, "DA_species_within_CSEO_supp.png"),
        plot = p_cseo, width = within_da_fig_size["width"], height = within_da_fig_size["height"], units = "in", dpi = 300
      )
      ggsave(
        filename = file.path(figure_dir, "DA_species_within_CHX_supp.pdf"),
        plot = p_chx, width = within_da_fig_size["width"], height = within_da_fig_size["height"], units = "in"
      )
      ggsave(
        filename = file.path(figure_dir, "DA_species_within_CHX_supp.png"),
        plot = p_chx, width = within_da_fig_size["width"], height = within_da_fig_size["height"], units = "in", dpi = 300
      )
    }
  }

  # Composition figure
  comp_plot <- make_composition_plot(long_df, rank_label, top_taxa, show_sample_labels[[rank_label]])
  ggsave(
    filename = file.path(figure_dir, paste0("taxonomic_composition_", rank_label, ".pdf")),
    plot = comp_plot, width = composition_fig_size["width"], height = composition_fig_size["height"], units = "in"
  )
  ggsave(
    filename = file.path(figure_dir, paste0("taxonomic_composition_", rank_label, ".png")),
    plot = comp_plot, width = composition_fig_size["width"], height = composition_fig_size["height"], units = "in", dpi = 300
  )

  rank_results[[rank_label]] <- list(
    long_df = long_df,
    pseudocount = pseudocount,
    rel_mat = rel_mat,
    meta_rank = meta_rank,
    primary_res = primary_res_rank,
    primary_chx_plot_data = primary_chx_plot_data
  )

  qc_add("")
}

# ----------------------------
# Combined CHX vs H2O manuscript figure (genus + species)
# ----------------------------
if (!is.null(rank_results$genus$primary_chx_plot_data) &&
    !is.null(rank_results$species$primary_chx_plot_data)) {
  da_font_family <- choose_da_font_family()
  genus_chx_plot <- rank_results$genus$primary_chx_plot_data
  species_chx_plot <- rank_results$species$primary_chx_plot_data
  n_genus <- nrow(genus_chx_plot$data)
  n_species <- nrow(species_chx_plot$data)
  row_height_mm <- 6

  p_genus_chx <- plot_da_panel(
    genus_chx_plot$data,
    "Genus differential change vs H2O (CHX only)",
    genus_chx_plot$note,
    add_q_labels = TRUE,
    base_family = da_font_family,
    base_size = 9,
    title_size = 10,
    subtitle_size = 9,
    q_label_size_pt = 9,
    show_legend = FALSE,
    compact_rows = TRUE,
    include_subtitle = FALSE,
    y_expand_mult = c(0.02, 0.02),
    y_expand_add = c(0, 0),
    x_label = NULL
  )

  p_species_chx <- plot_da_panel(
    species_chx_plot$data,
    "Species differential change vs H2O (CHX only)",
    species_chx_plot$note,
    add_q_labels = TRUE,
    base_family = da_font_family,
    base_size = 9,
    title_size = 10,
    subtitle_size = 9,
    q_label_size_pt = 9,
    show_legend = FALSE,
    compact_rows = TRUE,
    include_subtitle = FALSE,
    y_expand_mult = c(0.02, 0.02),
    y_expand_add = c(0, 0)
  )

  # Match adjacent row spacing across panels by fixing the panel row height
  # after ggplotGrob(), using the same row-height constant for both plots.
  panel_height_genus_mm <- max(n_genus - 1, 1) * row_height_mm
  panel_height_species_mm <- max(n_species - 1, 1) * row_height_mm

  genus_grob <- set_plot_panel_height(p_genus_chx, panel_height_genus_mm)
  species_grob <- set_plot_panel_height(p_species_chx, panel_height_species_mm)

  genus_total_height_mm <- grob_total_height_mm(genus_grob)
  species_total_height_mm <- grob_total_height_mm(species_grob)
  combined_da_height <- (genus_total_height_mm + species_total_height_mm + 16) / 25.4

  combined_da_caption <- paste(
    "Filled black circle = BH-FDR q < 0.05; open circle = 0.05 <= q < 0.10;",
    "horizontal line = 95% CI for CLR log-ratio effect (log2 units); vertical line at 0 = no differential change.\n",
    "Positive = greater increase (or smaller decrease) than H2O;",
    "negative = greater decrease (or smaller increase) than H2O."
  )

  p_combined_da_compact <- (wrap_elements(full = genus_grob) / wrap_elements(full = species_grob)) +
    plot_layout(heights = c(genus_total_height_mm, species_total_height_mm)) +
    plot_annotation(
      caption = combined_da_caption,
      theme = theme(
        text = element_text(family = da_font_family, size = 9),
        plot.caption = element_text(size = 9, family = da_font_family, hjust = 0, lineheight = 1.05),
        plot.margin = margin(4, 8, 4, 5.5)
      )
    )

  save_pdf_plot(
    filename = file.path(figure_dir, "DA_CHX_vs_H2O_genus_species_combined_compact.pdf"),
    plot = p_combined_da_compact,
    width = combined_da_fig_size["width"],
    height = combined_da_height
  )
  save_png_plot(
    filename = file.path(figure_dir, "DA_CHX_vs_H2O_genus_species_combined_compact.png"),
    plot = p_combined_da_compact,
    width = combined_da_fig_size["width"],
    height = combined_da_height,
    dpi = 300
  )

  qc_add(
    "Saved compact combined CHX vs H2O manuscript figure using row_height_mm = ",
    row_height_mm,
    "; n_genus = ",
    n_genus,
    "; n_species = ",
    n_species,
    "; font family = ",
    da_font_family
  )
}

# ----------------------------
# Bacillota/Bacteroidota ratio (phylum)
# ----------------------------
if (run_phylum_ratio && !is.null(rank_results$phylum)) {
  phylum_long <- rank_results$phylum$long_df
  phylum_pseudo <- rank_results$phylum$pseudocount

  taxa_present <- unique(phylum_long$Taxon)
  use_updated <- all(c("Bacillota", "Bacteroidota") %in% taxa_present)
  use_old <- all(c("Firmicutes", "Bacteroidetes") %in% taxa_present)

  if (use_updated) {
    bac <- "Bacillota"
    bact <- "Bacteroidota"
    ratio_label <- "Bacillota/Bacteroidota ratio (formerly Firmicutes/Bacteroidetes)"
  } else if (use_old) {
    bac <- "Firmicutes"
    bact <- "Bacteroidetes"
    ratio_label <- "Firmicutes/Bacteroidetes ratio"
  } else {
    stop("Could not find Bacillota/Bacteroidota or Firmicutes/Bacteroidetes in phylum table.")
  }

  qc_add("Ratio analysis using: ", bac, " / ", bact)

  ratio_df <- phylum_long %>%
    filter(Taxon %in% c(bac, bact)) %>%
    select(SampleID, SubjectID, Group, Time, Taxon, RelativeAbundance) %>%
    pivot_wider(names_from = Taxon, values_from = RelativeAbundance, values_fill = 0)

  ratio_df <- ratio_df %>%
    mutate(
      ratio = (.data[[bac]] + phylum_pseudo) / (.data[[bact]] + phylum_pseudo),
      log10_ratio = log10(ratio)
    )

  # Mixed model on log10 ratio
  ratio_model <- lmer(log10_ratio ~ Group * Time + (1 | SubjectID), data = ratio_df, REML = FALSE,
                      control = lmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 1e5)))

  emm_ratio <- emmeans(ratio_model, ~ Group * Time)
  emm_ratio_df <- as.data.frame(emm_ratio)
  ratio_contrast_list <- build_contrast_vectors(emm_ratio_df)
  if (!include_exploratory_contrast) ratio_contrast_list$exploratory_CHX_vs_CSEO <- NULL
  ratio_cont <- contrast(emm_ratio, ratio_contrast_list)
  ratio_res <- summary(ratio_cont, infer = TRUE) %>%
    mutate(
      estimate_clr = estimate,
      se_clr = SE,
      p_value = p.value,
      ci_low_clr = lower.CL,
      ci_high_clr = upper.CL,
      clr_log2_effect = estimate_clr * log2(10),
      ci_low_clr_log2 = ci_low_clr * log2(10),
      ci_high_clr_log2 = ci_high_clr * log2(10)
    ) %>%
    select(contrast, estimate_clr, se_clr, p_value, ci_low_clr, ci_high_clr,
           clr_log2_effect, ci_low_clr_log2, ci_high_clr_log2)

  # FDR within families (primary and within)
  ratio_primary <- ratio_res %>% filter(str_detect(contrast, "^primary_")) %>%
    mutate(q_value = p.adjust(p_value, method = "BH"))
  ratio_within <- ratio_res %>% filter(str_detect(contrast, "^within_")) %>%
    mutate(q_value = p.adjust(p_value, method = "BH"))
  ratio_expl <- ratio_res %>% filter(str_detect(contrast, "^exploratory_")) %>%
    mutate(q_value = p.adjust(p_value, method = "BH"))

  ratio_out <- bind_rows(ratio_primary, ratio_within, ratio_expl)
  write_csv(ratio_out, file.path(table_dir, "Bacillota_Bacteroidota_ratio_results.csv"))

  # Plot ratio
  summary_ratio <- ratio_df %>%
    group_by(Group, Time) %>%
    summarise(
      mean = mean(log10_ratio, na.rm = TRUE),
      se = sd(log10_ratio, na.rm = TRUE) / sqrt(n()),
      ci = 1.96 * se,
      .groups = "drop"
    )

  p_ratio <- ggplot(ratio_df, aes(x = Time, y = log10_ratio, color = Group)) +
    geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.6),
               alpha = 0.6, size = 1.8) +
    geom_errorbar(
      data = summary_ratio,
      aes(x = Time, y = mean, ymin = mean - ci, ymax = mean + ci, color = Group),
      width = 0.2,
      position = position_dodge(width = 0.6),
      inherit.aes = FALSE
    ) +
    geom_point(
      data = summary_ratio,
      aes(x = Time, y = mean, color = Group),
      position = position_dodge(width = 0.6),
      size = 2.4,
      inherit.aes = FALSE
    ) +
    labs(
      title = ratio_label,
      subtitle = "Mean ± 95% CI with raw points",
      y = "log10 ratio",
      x = NULL
    ) +
    theme_minimal(base_size = 11) +
    theme(
      plot.title = element_text(face = "bold")
    )

  ggsave(
    filename = file.path(figure_dir, "Bacillota_Bacteroidota_ratio_EOsPerio.pdf"),
    plot = p_ratio, width = ratio_fig_size["width"], height = ratio_fig_size["height"], units = "in"
  )
  ggsave(
    filename = file.path(figure_dir, "Bacillota_Bacteroidota_ratio_EOsPerio.png"),
    plot = p_ratio, width = ratio_fig_size["width"], height = ratio_fig_size["height"], units = "in", dpi = 300
  )
} else if (!run_phylum_ratio) {
  qc_add("Phylum ratio analysis disabled in active pipeline (run_phylum_ratio = FALSE).")
}
qc_add("All analyses complete. Outputs saved to: ", results_root)
qc_flush()
